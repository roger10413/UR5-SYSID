"""GNN 概念驗證第二版：讀 train_lodo.py 存下的預測，算偵測統計量、模擬故障、溫度影響（不用 torch）。

偵測統計量（每個檢查單位＝一次六軸、一批暖機、一次取放；每軸一個；單位都是「等效庫倫摩擦電流 %」= ÷(Tc/k)）：
- s_fric = mean(殘差 × sign(target_qd))，只取有在動的窗口：抓摩擦（跟著運動方向變號）。
- s_load = mean(殘差)，全部窗口：抓控制器不知道的重量（重力和方向無關）。

門檻（跨天）：測試某一天時，門檻 = 3 × 其他天同一種動作、同一軸統計量的 RMS。
不拿同一天的資料定門檻（gnn_proto.py 是用全部天，偏樂觀）。

模擬故障（都只加在沒看過的那一天的殘差上；預測不看電流，所以加在電流上＝加在殘差上）：
- 摩擦：某一軸 s_fric 加 α%（α = 2～30），看該軸有沒有超過門檻、|z| 最大的是不是那一軸。
- 綁重物：在某一節連桿的重心（UR 官方 DH 參數）綁 m kg，照每一筆的實際姿態算多出的重力力矩，
  ÷ k_axis 換成電流，算出各軸 s_load 的變化；任一軸 |z| > 3 算偵測到；
  定位：對每個候選位置用最小平方配一個質量（≥ 0），殘差最小的就是判定位置。
- 低速磨耗：某一軸摩擦增加 α%·g(v)，g(v) = exp(−(|v|/v_s)^1.3)（Bittencourt 2011 的形狀），v_s 掃
  inf（＝上面的均勻增加）、0.76（論文換算到關節側）、0.2、0.05（後兩個是敏感度分析）；
  統計量用全速度平均的 s_fric，以及只取 |target_qd| ≤ 0.03 的 s_fric_lo（門檻一樣用其他天的 RMS）。
- 溫度：暖機每一批的 s_fric 對該批平均溫度的斜率（%/°C），給溫度和不給溫度的模型比較。

用法：python analysis/gnn/evaluate.py [lodo 資料夾]（預設最新的 lodo_*）
輸出：<lodo 資料夾>/eval_<時間戳>/（CSV、英文檔名的圖）
"""
import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lib"))
import arm_model as am  # noqa: E402  只用 DH 參數、連桿重心

ROOT = Path(os.environ.get("UR5_DATA_ROOT", r"F:\cluade_code\ur5"))
THR = 3.0
ALPHAS = (2, 5, 10, 20, 30)
MASSES = (0.2, 0.5, 1.0)
MIN_MOVING = 20
# 綁重物的位置：名稱 → (座標系編號 frames[k]，該座標系下的位置 [m])；k 之前的關節（0～k-1）會受影響
LOAD_SITES = {
    "upper_arm": (2, am.LINK_COM[1]),
    "forearm": (3, am.LINK_COM[2]),
    "wrist1": (4, am.LINK_COM[3]),
    "flange": (6, am.TOOL_COG),
}
KINDS = ("SIX", "PICK", "WARMUP")
# 低速磨耗（Bittencourt 2011 的形狀）：某一軸在速度 v 的摩擦增加量 = α% × g(v)，g(v) = exp(−(|v|/v_s)^1.3)，
# v = |target_qd|（關節側）。α 定義成速度趨近 0 時的增加量（% 庫倫摩擦電流）。
# v_s = inf 就是「每個速度加一樣多」（對照）；0.76 是論文 77 rad/s（馬達側）÷ 減速比 101 的換算；
# 0.2、0.05 不是文獻值，是「假如磨耗比論文更集中在低速」的敏感度分析。
WEAR_VS = (math.inf, 0.76, 0.2, 0.05)
WEAR_SHAPE = 1.3
LOW_V = 0.03          # 低速統計量 s_fric_lo 只取 0 < |target_qd| ≤ LOW_V 的窗口


# ---------------------------------------------------------------- 物理
def fk_batch(q):
    """UR5 官方 DH，一次算 N 筆姿態：回傳 7 個 [N, 4, 4]（frames[k] 是第 k 軸之後的座標系）。"""
    n = len(q)
    T = np.broadcast_to(np.eye(4), (n, 4, 4)).copy()
    frames = [T.copy()]
    for k, (d, a, al) in enumerate(zip(am.DH_D, am.DH_A, am.DH_ALPHA)):
        ct, st = np.cos(q[:, k]), np.sin(q[:, k])
        ca, sa = math.cos(al), math.sin(al)
        A = np.zeros((n, 4, 4))
        A[:, 0, 0], A[:, 0, 1], A[:, 0, 2], A[:, 0, 3] = ct, -st * ca, st * sa, a * ct
        A[:, 1, 0], A[:, 1, 1], A[:, 1, 2], A[:, 1, 3] = st, ct * ca, -ct * sa, a * st
        A[:, 2, 1], A[:, 2, 2], A[:, 2, 3] = sa, ca, d
        A[:, 3, 3] = 1.0
        T = T @ A
        frames.append(T.copy())
    return frames


def unit_load_torque(frames, site, g=9.81):
    """1 kg 點質量綁在 site，撐住重力要多出的六軸力矩 [N, 6] N·m（正負號同 arm_model.gravity_torque）。"""
    k, com = LOAD_SITES[site]
    c = np.einsum("nij,j->ni", frames[k][:, :3, :3], np.asarray(com, float)) + frames[k][:, :3, 3]
    up = np.array([0.0, 0.0, g])
    tau = np.zeros((len(c), 6))
    for j in range(k):
        r = c - frames[j][:, :3, 3]
        tau[:, j] = np.einsum("ni,ni->n", np.cross(r, up), frames[j][:, :3, 2])
    return tau


def check_unit_load_torque():
    """自我檢查：把官方連桿質量放回各重心，總和要等於 arm_model.gravity_torque（payload 0）。"""
    rng = np.random.default_rng(0)
    q = rng.uniform(-math.pi, math.pi, (5, 6))
    fr = fk_batch(q)
    k_com = [(i + 1, am.LINK_COM[i]) for i in range(6)]
    for n in range(5):
        tot = np.zeros(6)
        for (k, com), m in zip(k_com, am.LINK_M):
            LOAD_SITES["_tmp"] = (k, com)
            tot += m * unit_load_torque([f[n:n + 1] for f in fr], "_tmp")[0]
        ref = am.gravity_torque(q[n], 0.0)
        assert np.allclose(tot, ref, atol=1e-9), (tot, ref)
    LOAD_SITES.pop("_tmp", None)


def health_constants():
    """各軸 k_axis 與庫倫摩擦電流 Tc/k [A]（最近一次 health_record 的合格量測平均）。"""
    rec = pd.read_csv(sorted(ROOT.glob("health/health_*/health_record.csv"))[-1])
    rec = rec[rec["eligible"].astype(str).str.lower().isin(["true", "1"])]
    k = np.array([float(s.split("/")[int(j)]) for s, j in zip(rec["k_axis"].astype(str), rec["joint"])])
    K = pd.Series(k).groupby(rec["joint"].to_numpy()).mean()
    F = (rec["Tc"].to_numpy() / k)
    F = pd.Series(F).groupby(rec["joint"].to_numpy()).mean()
    return np.array([K[j] for j in range(6)]), np.array([F[j] for j in range(6)])


# ---------------------------------------------------------------- 統計量
def wear_gain(v, vs):
    """低速磨耗的速度形狀 g(v)：v → 0 時 1；v_s = inf 時處處 1。"""
    if math.isinf(vs):
        return np.ones_like(v)
    return np.exp(-(np.abs(v) / vs) ** WEAR_SHAPE)


def vs_tag(vs):
    return "inf" if math.isinf(vs) else f"{vs:g}"


def wear_means(tqd, C, moving):
    """每個檢查單位、每軸：在動窗口（全部、低速）的 mean g(v)。和模型無關，算一次。"""
    low = moving & (np.abs(tqd) <= LOW_V)
    out = {}
    for ci in np.unique(C):
        m = C == ci
        for j in range(6):
            mv, ml = m & moving[:, j], m & low[:, j]
            row = {"n_low": int(ml.sum())}
            for vs in WEAR_VS:
                t = vs_tag(vs)
                row[f"g_{t}"] = float(wear_gain(tqd[mv, j], vs).mean()) if mv.any() else np.nan
                row[f"glo_{t}"] = float(wear_gain(tqd[ml, j], vs).mean()) if ml.any() else np.nan
            out[(int(ci), j)] = row
    return out, low


def check_stats(res, C, sgn, moving, F, checks, model, seed, temp, low=None, wm=None):
    rows = []
    for ci in np.unique(C):
        m = C == ci
        for j in range(6):
            mv = m & moving[:, j]
            nmv = int(mv.sum())
            s_f = np.mean(res[mv, j] * sgn[mv, j]) if nmv >= MIN_MOVING else np.nan
            row = {"model": model, "seed": seed, "check": int(ci), "day": checks.at[ci, "day"],
                   "kind": checks.at[ci, "kind"], "run": checks.at[ci, "run"], "file": checks.at[ci, "file"],
                   "joint": j, "s_fric": 100 * s_f / F[j], "s_load": 100 * np.mean(res[m, j]) / F[j],
                   "temp": float(np.mean(temp[m, j])), "n_moving": nmv}
            if low is not None:
                ml = m & low[:, j]
                s_lo = np.mean(res[ml, j] * sgn[ml, j]) if ml.sum() >= MIN_MOVING else np.nan
                row["s_fric_lo"] = 100 * s_lo / F[j]
                row.update(wm[(int(ci), j)])
            rows.append(row)
    return rows


def out_of_day_rms(S, stat):
    """每一列加上 rms_<stat>：同 model、seed、kind、joint，但只用其他天的檢查單位（至少 2 個）。"""
    out = np.full(len(S), np.nan)
    for _, g in S.groupby(["model", "seed", "kind", "joint"]):
        for day in g["day"].unique():
            other = g.loc[g["day"] != day, stat].dropna()
            if len(other) >= 2:
                out[g.index[g["day"] == day]] = np.sqrt(np.mean(other ** 2))
    S[f"rms_{stat}"] = out


# ---------------------------------------------------------------- 主程式
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("lodo", nargs="?")
    args = ap.parse_args()
    check_unit_load_torque()

    lodo = Path(args.lodo) if args.lodo else sorted((ROOT / "gnn").glob("lodo_*"))[-1]
    meta = json.loads((lodo / "meta.json").read_text(encoding="utf-8"))
    ds = Path(meta["dataset"])
    if not ds.exists():                    # 在 Colab 訓練、回本機評估：路徑不同，用同名檔
        ds = ROOT / "gnn" / Path(meta["dataset"].replace("\\", "/")).name
    d = np.load(ds, allow_pickle=False)
    X, Y, C = d["X"], d["Y"].astype(np.float64), d["check"]
    checks = pd.DataFrame(json.loads(str(d["checks"])))
    P = np.load(lodo / "preds.npz")
    keys = sorted(P.files)
    K, F = health_constants()
    print(f"{lodo.name}：{len(keys)} 組預測 {keys}")
    print("k_axis：", np.round(K, 2), " 摩擦電流 Tc/k [A]：", np.round(F, 3))

    out = lodo / f"eval_{time.strftime('%Y%m%d_%H%M%S')}"
    out.mkdir()
    tqd = X[..., 2]
    moving = np.abs(tqd) > meta["move_eps"]
    sgn = np.sign(tqd) * moving
    temp = X[..., 4]
    kind_of = checks["kind"].to_numpy()[C]
    wm, low = wear_means(tqd, C, moving)

    # 綁 1 kg 在各位置時，每個檢查單位、每軸 s_load 的變化（%F）
    frames = fk_batch(X[..., 0].astype(np.float64))
    dload = {}
    for site in LOAD_SITES:
        di = unit_load_torque(frames, site) / K                 # [N, 6] A per kg
        dload[site] = {int(ci): 100 * di[C == ci].mean(axis=0) / F for ci in np.unique(C)}
    del frames

    rmse_rows, stat_rows = [], []
    for key in keys:
        model, seed = key.rsplit("__s", 1)
        pred = P[key].astype(np.float64)
        res = Y - pred
        for kind in KINDS:
            mk = kind_of == kind
            if mk.any():
                for j in range(6):
                    rm = np.sqrt(np.mean(res[mk, j] ** 2))
                    rmse_rows.append({"model": model, "seed": int(seed), "kind": kind, "joint": j,
                                      "rmse_pctF": 100 * rm / F[j]})
        stat_rows += check_stats(res, C, sgn, moving, F, checks, model, int(seed), temp, low, wm)
    R = pd.DataFrame(rmse_rows)
    S = pd.DataFrame(stat_rows)
    out_of_day_rms(S, "s_fric")
    out_of_day_rms(S, "s_load")
    out_of_day_rms(S, "s_fric_lo")
    S["z_fric"] = S["s_fric"] / S["rms_s_fric"]
    S["z_load"] = S["s_load"] / S["rms_s_load"]
    R.to_csv(out / "pred_rmse.csv", index=False)
    S.to_csv(out / "check_stats.csv", index=False)

    # 健康時誤報：單軸 |z| > 3 的比例；每個檢查單位「任一軸」超過的比例
    fa_rows = []
    for (model, kind), g in S.groupby(["model", "kind"]):
        for stat in ("fric", "load"):
            z = g[f"z_{stat}"].dropna()
            anyj = g.dropna(subset=[f"z_{stat}"]).groupby(["seed", "check"])[f"z_{stat}"].apply(
                lambda v: (np.abs(v) > THR).any())
            fa_rows.append({"model": model, "kind": kind, "stat": stat, "n": len(z),
                            "false_alarm_joint": float((np.abs(z) > THR).mean()) if len(z) else np.nan,
                            "false_alarm_check": float(anyj.mean()) if len(anyj) else np.nan})
    FA = pd.DataFrame(fa_rows)
    FA.to_csv(out / "false_alarm.csv", index=False)

    # 模擬摩擦故障
    fr_rows = []
    for (model, seed, kind), g in S.groupby(["model", "seed", "kind"]):
        zf = g.pivot_table(index="check", columns="joint", values="s_fric")
        rf = g.pivot_table(index="check", columns="joint", values="rms_s_fric")
        ok = zf.notna().all(axis=1) & rf.notna().all(axis=1)
        zf, rf = zf[ok].to_numpy(), rf[ok].to_numpy()
        for a in ALPHAS:
            det = hit = tot = 0
            for s, r in zip(zf, rf):
                for k in range(6):
                    v = s.copy()
                    v[k] += a
                    z = np.abs(v / r)
                    dk = z[k] > THR
                    det += dk
                    hit += dk and int(np.argmax(z)) == k
                    tot += 1
            if tot:
                fr_rows.append({"model": model, "seed": seed, "kind": kind, "alpha_pct": a,
                                "detect": det / tot, "localize": hit / tot, "n": tot})
    FR = pd.DataFrame(fr_rows)
    FR.to_csv(out / "friction_fault.csv", index=False)

    # 模擬低速磨耗：某一軸摩擦增加 α%·g(v)；統計量是全速度平均時 s_fric 加 α·mean g，
    # 只取低速窗口時 s_fric_lo 加 α·mean_low g（門檻同樣用其他天的 RMS）
    WR, WM = wear_fault(S)
    WR.to_csv(out / "friction_wear.csv", index=False)
    WM.to_csv(out / "friction_wear_mdc.csv", index=False)

    # 模擬綁重物
    sites = list(LOAD_SITES)
    ld_rows = []
    for (model, seed, kind), g in S.groupby(["model", "seed", "kind"]):
        sl = g.pivot_table(index="check", columns="joint", values="s_load")
        rl = g.pivot_table(index="check", columns="joint", values="rms_s_load")
        ok = sl.notna().all(axis=1) & rl.notna().all(axis=1)
        sl, rl = sl[ok], rl[ok]
        for site in sites:
            for mass in MASSES:
                det = hit = tot = 0
                for ci in sl.index:
                    r = rl.loc[ci].to_numpy()
                    z = (sl.loc[ci].to_numpy() + mass * dload[site][ci]) / r
                    detected = np.abs(z).max() > THR
                    best, best_err = None, np.inf
                    for cand in sites:
                        p = dload[cand][ci] / r
                        mh = max(0.0, float(p @ z) / float(p @ p))
                        err = float(np.sum((z - mh * p) ** 2))
                        if err < best_err:
                            best, best_err = cand, err
                    det += detected
                    hit += detected and best == site
                    tot += 1
                if tot:
                    ld_rows.append({"model": model, "seed": seed, "kind": kind, "site": site, "mass_kg": mass,
                                    "detect": det / tot, "localize": hit / tot, "n": tot})
    LD = pd.DataFrame(ld_rows)
    LD.to_csv(out / "load_fault.csv", index=False)

    # 綁 1 kg 的訊號大小（各位置、各動作的中位數，%F）：給上機規劃用
    sig_rows = []
    for site in sites:
        for kind in KINDS:
            cis = [int(c) for c in checks.index[checks["kind"] == kind]]
            if cis:
                v = np.median(np.abs(np.array([dload[site][c] for c in cis])), axis=0)
                sig_rows.append({"site": site, "kind": kind, **{f"J{j}": v[j] for j in range(6)}})
    SIG = pd.DataFrame(sig_rows)
    SIG.to_csv(out / "load_signal_1kg.csv", index=False)

    # 溫度：s_fric 對每批平均溫度的斜率（WARMUP、SIX）
    te_rows = []
    for (model, seed, kind, j), g in S.groupby(["model", "seed", "kind", "joint"]):
        g = g.dropna(subset=["s_fric"])
        if kind in ("WARMUP", "SIX") and len(g) >= 5 and np.ptp(g["temp"]) > 1.0:
            slope, icpt = np.polyfit(g["temp"], g["s_fric"], 1)
            te_rows.append({"model": model, "seed": seed, "kind": kind, "joint": j,
                            "slope_pct_per_C": slope, "r": float(np.corrcoef(g["temp"], g["s_fric"])[0, 1]),
                            "temp_span_C": float(np.ptp(g["temp"])), "n": len(g)})
    TE = pd.DataFrame(te_rows)
    TE.to_csv(out / "temp_effect.csv", index=False)

    summarize(R, S, FA, FR, LD, SIG, TE)
    wear_summary(S, WR, WM)
    plot(S, FR, LD, out)
    plot_wear(WM, out)
    pi_summary(lodo, out)
    print(f"\n輸出：{out}")


WEAR_STATS = (("all", "s_fric", "g_"), ("low", "s_fric_lo", "glo_"))


def wear_fault(S):
    """低速磨耗模擬。回傳（偵測／定位比例, 每個檢查單位每軸的最小可偵測 α = 3·RMS ÷ mean g 的平均）。"""
    rows, mrows = [], []
    for (model, seed, kind), g in S.groupby(["model", "seed", "kind"]):
        for stat, col, gp in WEAR_STATS:
            s = g.pivot_table(index="check", columns="joint", values=col)
            r = g.pivot_table(index="check", columns="joint", values=f"rms_{col}")
            for vs in WEAR_VS:
                t = vs_tag(vs)
                G = g.pivot_table(index="check", columns="joint", values=f"{gp}{t}")
                idx = s.index.intersection(r.index).intersection(G.index)
                if not len(idx) or s.shape[1] < 6 or r.shape[1] < 6 or G.shape[1] < 6:
                    continue
                sv, rv, gv = s.loc[idx].to_numpy(), r.loc[idx].to_numpy(), G.loc[idx].to_numpy()
                ok = np.isfinite(sv).all(1) & np.isfinite(rv).all(1) & np.isfinite(gv).all(1)
                sv, rv, gv = sv[ok], rv[ok], gv[ok]
                if not len(sv):
                    continue
                mdc = THR * rv / gv
                for j in range(6):
                    mrows.append({"model": model, "seed": seed, "kind": kind, "stat": stat, "v_s": t,
                                  "joint": j, "mean_g": float(gv[:, j].mean()), "mdc_pct": float(mdc[:, j].mean()),
                                  "n": len(sv)})
                for a in ALPHAS:
                    det = hit = tot = 0
                    for sc, rc, gc in zip(sv, rv, gv):
                        for k in range(6):
                            v = sc.copy()
                            v[k] += a * gc[k]
                            z = np.abs(v / rc)
                            dk = z[k] > THR
                            det += dk
                            hit += dk and int(np.argmax(z)) == k
                            tot += 1
                    rows.append({"model": model, "seed": seed, "kind": kind, "stat": stat, "v_s": t,
                                 "alpha_pct": a, "detect": det / tot, "localize": hit / tot, "n": tot})
    return pd.DataFrame(rows), pd.DataFrame(mrows)


def wear_summary(S, WR, WM):
    if not len(WM):
        return
    first = S[S["model"] == S["model"].iloc[0]]
    first = first[first["seed"] == first["seed"].iloc[0]]
    gcols = [c for c in first.columns if c.startswith(("g_", "glo_"))]
    print(f"\n== 低速磨耗：各動作在動窗口的 mean g(v)（全部 g_、|qd| ≤ {LOW_V} 的 glo_），檢查單位與軸平均 ==")
    print(first.groupby("kind")[gcols + ["n_low", "n_moving"]].mean().round(3).to_string())
    print("\n== 低速磨耗：最小可偵測 α（% 庫倫摩擦電流，速度 → 0 時的增加量），六軸平均 ==")
    t = WM.groupby(["kind", "stat", "model", "v_s"])["mdc_pct"].mean().unstack("v_s")
    print(t[[vs_tag(v) for v in WEAR_VS if vs_tag(v) in t.columns]].round(1).to_string())
    print("\n== 低速磨耗：α = 5、10 % 時偵測到而且指對軸的比例 ==")
    w = WR[WR["alpha_pct"].isin([5, 10])]
    t = w.groupby(["kind", "stat", "model", "alpha_pct", "v_s"])["localize"].mean().unstack("v_s")
    print(t[[vs_tag(v) for v in WEAR_VS if vs_tag(v) in t.columns]].round(2).to_string())


WEAR_PLOT_MODELS = ("linear+phys", "indep+phys", "gnn+phys", "gat+phys", "pigat-l0", "pigat-l1")


def plot_wear(WM, out):
    """圖：最小可偵測 α 對 v_s；列 = 動作（SIX、WARMUP），欄 = 統計量（全速度平均、只取低速）。"""
    if not len(WM):
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tags = [vs_tag(v) for v in WEAR_VS]
    models = [m for m in WEAR_PLOT_MODELS if m in set(WM["model"])] or sorted(set(WM["model"]))[:6]
    markers = ["o", "s", "^", "D", "v", "P", "X", "*"]
    kinds = [k for k in ("SIX", "WARMUP") if k in set(WM["kind"])]
    fig, axes = plt.subplots(len(kinds), 2, figsize=(13, 4.5 * len(kinds)), squeeze=False, sharex=True)
    for i, kind in enumerate(kinds):
        for c, (stat, _, _) in enumerate(WEAR_STATS):
            ax = axes[i, c]
            for mi, m in enumerate(models):
                g = WM[(WM.kind == kind) & (WM.stat == stat) & (WM.model == m)]
                if not len(g):
                    continue
                # 六軸平均；誤差棒 = 兩個 seed 的範圍
                per_seed = g.groupby(["seed", "v_s"])["mdc_pct"].mean().unstack("v_s")
                per_seed = per_seed[[t for t in tags if t in per_seed.columns]]
                xs = [tags.index(t) for t in per_seed.columns]
                mean = per_seed.mean().to_numpy()
                lo, hi = mean - per_seed.min().to_numpy(), per_seed.max().to_numpy() - mean
                ax.errorbar(xs, mean, yerr=[lo, hi], marker=markers[mi], capsize=3, label=m)
            ys = WM[(WM.kind == kind) & (WM.stat == stat) & WM.model.isin(models)]
            ys = ys.groupby(["model", "seed", "v_s"])["mdc_pct"].mean()
            if len(ys) and ys.min() > 0 and ys.max() / ys.min() > 10:   # 線性模型在暖機低速窗口大很多：改對數軸
                ax.set_yscale("log")
            ax.set_title(f"{kind}, {'all moving windows' if stat == 'all' else f'|qd| <= {LOW_V} rad/s only'}")
            ax.set_xticks(range(len(tags)))
            ax.set_xticklabels(["uniform (inf)", "0.76 (paper)", "0.2", "0.05"])
            ax.set_ylabel("min. detectable wear alpha (% Coulomb current at v->0)")
            ax.grid(alpha=0.3)
            if i == len(kinds) - 1:
                ax.set_xlabel("wear characteristic speed v_s [rad/s, joint side]")
    axes[0, 0].legend(fontsize=9)
    fig.suptitle("Low-speed wear (Bittencourt 2011 shape): six-joint mean, error bar = seed range")
    fig.tight_layout()
    fig.savefig(out / "fig_wear_mdc.png", dpi=130)
    plt.close(fig)


def pi_summary(lodo, out):
    """PI 模型學到的 Tc、B、溫度係數，和 hi-v2 健康指標（30 °C 換算、合格量測平均）對照。"""
    path = lodo / "pi_params.csv"
    if not path.exists():
        return
    pp = pd.read_csv(path)
    rec = pd.read_csv(sorted(ROOT.glob("health/health_*/health_record.csv"))[-1])
    rec = rec[rec["eligible"].astype(str).str.lower().isin(["true", "1"])]
    hi = rec.groupby("joint")[["Tc_30", "B_30"]].agg(["mean", "std"])
    rows = []
    for j in range(6):
        row = {"joint": j, "hi_Tc30_Nm": hi.loc[j, ("Tc_30", "mean")], "hi_Tc30_sd": hi.loc[j, ("Tc_30", "std")],
               "hi_B30_Nm_s_rad": hi.loc[j, ("B_30", "mean")], "hi_B30_sd": hi.loc[j, ("B_30", "std")]}
        for model, g in pp[pp.joint == j].groupby("model"):
            row[f"{model}_Tc_Nm"] = g["Tc_Nm"].mean()
            row[f"{model}_Tc_sd"] = g["Tc_Nm"].std()
            row[f"{model}_B_Nm_s_rad"] = g["B_Nm_s_rad"].mean()
            if "D_Nm_s2_rad2" in g and g["D_Nm_s2_rad2"].notna().any():
                row[f"{model}_D_Nm_s2_rad2"] = g["D_Nm_s2_rad2"].mean()
            row[f"{model}_ct_pct_C"] = g["ct_pct_per_C"].mean()
            row[f"{model}_cb_pct_C"] = g["cb_pct_per_C"].mean()
            row[f"{model}_gain"] = g["gain_tmom"].mean()
        rows.append(row)
    T = pd.DataFrame(rows)
    T.to_csv(out / "pi_params_vs_hi.csv", index=False)
    print("\n== PI 模型學到的物理參數（各測試天、seed 平均）vs hi-v2（30 °C） ==")
    show = ["joint", "hi_Tc30_Nm", "hi_B30_Nm_s_rad"] + [
        c for c in T.columns if c.endswith(("_Tc_Nm", "_B_Nm_s_rad", "_D_Nm_s2_rad2")) and not c.startswith("hi")]
    print(T[show].round(2).to_string(index=False))
    print("\n溫度係數（%/°C）與 target_moment 增益：")
    print(T[["joint"] + [c for c in T.columns if c.endswith(("_ct_pct_C", "_cb_pct_C", "_gain"))]]
          .round(2).to_string(index=False))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # λ = 0 時網路會吃掉摩擦、物理參數不可辨識，圖上不畫（數字仍在 CSV）
    models = sorted(m for m in pp["model"].unique() if not m.endswith("-l0"))
    marks = ["o", "s", "^", "D", "v", "P", "X", "<", ">", "h"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    for ax, (col, hcol, lab) in zip(axes, (("Tc_Nm", "Tc_30", "Coulomb Tc [N m]"),
                                           ("B_Nm_s_rad", "B_30", "viscous B [N m s/rad]"))):
        h = rec.groupby("joint")[hcol].agg(["mean", "std"]).reindex(range(6))
        ax.errorbar(range(6), h["mean"], yerr=h["std"], fmt="_", color="k", ms=28, mew=2.5, capsize=6,
                    label="hi-v2 (physics fit, 30 C)")
        for model, mk in zip(models, marks):
            g = pp[pp.model == model].groupby("joint")[col].agg(["mean", "min", "max"]).reindex(range(6))
            ax.errorbar(range(6), g["mean"], yerr=[g["mean"] - g["min"], g["max"] - g["mean"]], fmt=mk,
                        ms=7, capsize=3, alpha=0.8, label=model)
        ax.set_xticks(range(6), [f"J{j}" for j in range(6)])
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=8)
    fig.suptitle("Friction parameters learned by PI models vs physics health index (bars = range over folds)")
    fig.tight_layout()
    fig.savefig(out / "pi_params_vs_hi.png", dpi=150)
    plt.close(fig)


def summarize(R, S, FA, FR, LD, SIG, TE):
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    print("\n== 沒看過的那一天：電流預測 RMSE（% 摩擦電流），seed 平均 ==")
    print(R.groupby(["kind", "model", "joint"])["rmse_pctF"].mean().unstack("joint").round(1).to_string())
    md = S.groupby(["kind", "model", "joint"])["rms_s_fric"].mean() * THR
    print("\n== 最小可偵測摩擦變化 % = 3 × 跨天 RMS(s_fric)，各測試天與 seed 平均 ==")
    print(md.unstack("joint").round(1).to_string())
    print("\n== 健康時誤報率（單軸 |z|>3；每個檢查單位任一軸） ==")
    print(FA.set_index(["stat", "kind", "model"]).sort_index()[["false_alarm_joint", "false_alarm_check", "n"]]
          .round(3).to_string())
    print("\n== 模擬摩擦故障：偵測到而且指對軸的比例 ==")
    print(FR.groupby(["kind", "model", "alpha_pct"])["localize"].mean().unstack("alpha_pct").round(2).to_string())
    print("\n== 綁 1 kg 時各軸 s_load 的變化（%F，中位數） ==")
    print(SIG.set_index(["site", "kind"]).round(1).to_string())
    print("\n== 模擬綁重物：偵測到而且指對位置的比例 ==")
    print(LD.groupby(["kind", "site", "model", "mass_kg"])["localize"].mean().unstack("mass_kg").round(2).to_string())
    if len(TE):
        print("\n== 溫度：s_fric 對溫度的斜率（%/°C），seed 平均 ==")
        print(TE.groupby(["kind", "model", "joint"])["slope_pct_per_C"].mean().unstack("joint").round(2).to_string())


def plot(S, FR, LD, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    models = list(dict.fromkeys(S["model"]))
    # 折線圖只畫主要模型（消融版在 CSV 和印出的表裡）
    key = [m for m in models if not m.endswith(("-temp", "+Tint"))]
    marks = {"SIX": ("o", "#2f6db5"), "PICK": ("s", "#e8711a"), "WARMUP": ("^", "#7a7a7a")}

    # 圖 1：最小可偵測摩擦變化（各測試天的範圍當誤差棒；同一個 x 不錯開，用不同標記）
    g = S.groupby(["kind", "model", "joint", "day"])["rms_s_fric"].mean().reset_index()
    fig, axes = plt.subplots(2, 3, figsize=(16, 9), sharex=True)
    xs = np.arange(len(models))
    for j, ax in enumerate(axes.flat):
        for kind, (mk, col) in marks.items():
            v = g[(g.kind == kind) & (g.joint == j)].groupby("model")["rms_s_fric"].agg(["mean", "min", "max"])
            v = v.reindex(models) * THR
            if v["mean"].notna().any():
                ax.errorbar(xs, v["mean"], yerr=[v["mean"] - v["min"], v["max"] - v["mean"]], fmt=mk, color=col,
                            ms=8, capsize=3, label=kind, alpha=0.85)
        ax.set_title(f"J{j}")
        ax.set_yscale("log")
        ax.grid(alpha=0.3, which="both")
        ax.set_xticks(xs, models, rotation=40, ha="right")
        if j % 3 == 0:
            ax.set_ylabel("min detectable friction change [%]")
    axes.flat[0].legend()
    fig.suptitle("Min detectable friction increase (3 x out-of-day RMS); bars = range over test days")
    fig.tight_layout()
    fig.savefig(out / "min_detectable_friction.png", dpi=150)
    plt.close(fig)

    # 圖 2：模擬綁重物的定位率（列：動作；欄：位置）
    kinds = [k for k in ("SIX", "PICK") if k in set(LD.kind)]
    sites = list(dict.fromkeys(LD["site"]))
    if kinds:
        fig, axes = plt.subplots(len(kinds), len(sites), figsize=(4.2 * len(sites), 3.8 * len(kinds)),
                                 sharex=True, sharey=True, squeeze=False)
        gl = LD.groupby(["kind", "site", "model", "mass_kg"])["localize"].mean().reset_index()
        for r, kind in enumerate(kinds):
            for c, site in enumerate(sites):
                ax = axes[r, c]
                for model in key:
                    v = gl[(gl.kind == kind) & (gl.site == site) & (gl.model == model)]
                    ax.plot(v.mass_kg, v.localize, "o-", label=model)
                ax.set_title(f"{kind} / {site}")
                ax.set_ylim(-0.05, 1.05)
                ax.grid(alpha=0.3)
                if r == len(kinds) - 1:
                    ax.set_xlabel("attached mass [kg]")
                if c == 0:
                    ax.set_ylabel("detected and correct site")
        axes[0, -1].legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(out / "load_fault_localization.png", dpi=150)
        plt.close(fig)

    # 圖 3：模擬摩擦故障的定位率（一種動作一個子圖）
    kinds = [k for k in ("SIX", "PICK", "WARMUP") if k in set(FR.kind)]
    gf = FR.groupby(["kind", "model", "alpha_pct"])["localize"].mean().reset_index()
    fig, axes = plt.subplots(1, len(kinds), figsize=(5.5 * len(kinds), 4.5), sharey=True, squeeze=False)
    for ax, kind in zip(axes[0], kinds):
        for model in key:
            v = gf[(gf.kind == kind) & (gf.model == model)]
            ax.plot(v.alpha_pct, v.localize, "o-", label=model)
        ax.set_title(kind)
        ax.set_xlabel("injected friction increase [%]")
        ax.grid(alpha=0.3)
    axes[0, 0].set_ylabel("detected and correct joint")
    axes[0, -1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "friction_fault_localization.png", dpi=150)
    plt.close(fig)

    # 圖 4：暖機每一批的 s_fric 對溫度（有給溫度 vs 不給），一軸一個子圖
    pairs = [(m, m + "-temp") for m in models if m + "-temp" in models]
    w = S[(S.kind == "WARMUP") & (S.seed == 0)]
    if pairs and len(w):
        base, nt = pairs[0] if ("gnn+phys", "gnn+phys-temp") not in pairs else ("gnn+phys", "gnn+phys-temp")
        fig, axes = plt.subplots(2, 3, figsize=(15, 8.5))
        for j, ax in enumerate(axes.flat):
            for model, col, lab in ((base, "#2f6db5", f"{base} (with temperature)"),
                                    (nt, "#e8711a", f"{nt} (no temperature)")):
                v = w[(w.model == model) & (w.joint == j)].dropna(subset=["s_fric"])
                ax.plot(v["temp"], v["s_fric"], "o", color=col, ms=5, alpha=0.75, label=lab)
            ax.axhline(0, color="k", lw=0.8)
            ax.set_title(f"J{j}")
            ax.set_xlabel("joint temperature [C]")
            ax.grid(alpha=0.3)
            if j % 3 == 0:
                ax.set_ylabel("s_fric residual [% of Coulomb current]")
        axes.flat[0].legend(fontsize=8)
        fig.suptitle("Warm-up blocks: friction residual vs temperature (unseen day, seed 0)")
        fig.tight_layout()
        fig.savefig(out / "warmup_residual_vs_temp.png", dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    main()
