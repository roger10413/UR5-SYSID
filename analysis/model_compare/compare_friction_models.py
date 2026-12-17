"""
摩擦鑑別做法比較（離線，只讀六軸定速 FULL 的 CSV；不 import robot/，不改任何既有函式）
================================================================
目的：看換一種鑑別做法，健康指標重複量時會不會比較穩（同日 CV、跨天 MDC），而不是曲線貼得多好。

做法（每軸，正反轉各自回歸 τ = f(v)·方向 + C·方向，再合併 B = (B₊+B₋)/2、Tc = (C₊+C₋)/2，同現行）：
  M0 現行：x = 段內 RTDE 實際速度平均，0.05～0.20 五檔，普通最小平方（應與 health_index 的 B、Tc 相同）
  M1：同 M0，x 改用指令速度（±速度檔）
  M2：冪次 τ = B·|v|^α·方向 + C·方向，x = 指令速度，九檔全用；α 每軸固定（全部資料合併掃描取殘差最小）
  M3：同 M1，加權最小平方，每檔權重 = 1 / 該檔段平均力矩的同日重複變異（三天合併）
  M5：Madsen 等（2020, Control Eng. Practice 101:104462）的速度項 τ = B·v − B2·|v|·v + C，x = 指令速度，九檔全用
  溫度：Tc、B、τ_f(0.20) 分別用 k、k/2、0 換算到 30 °C（k = health_index.TEMP_COEF）；
        另試「溫度只影響黏滯項」（Madsen 2020）：τ(0.20) = Tc（不換算）+ 黏滯項 /(1 + k_B·(T − 30))（M1、M5；
        M5 的黏滯項借用線性 B 的係數 k_B，只是近似）

指標：
  同日 CV% = 同日重複合併標準差 s_w ÷ 總平均
  跨天 MDC% = t975(天數−1)·s_day·√(1 + 1/天數) ÷ 總平均（同 health_index.baseline_table，s_day = 日平均的標準差）
  速度範圍一致性（J1、J3、J4）：低速段與 0.05～0.20 各自算的 B 比值

用法：python analysis/model_compare/compare_friction_models.py [--data-root F:\\cluade_code\\ur5] [--refresh]
段落表快取在輸出根目錄 segments_cache.csv（--refresh 重抽）。
"""

import argparse
import glob
import math
import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "analysis", "lib"))
sys.path.insert(0, os.path.join(ROOT, "analysis", "health"))
import constvel_fit as cf      # noqa: E402
import health_index as hx      # noqa: E402

EXCLUDE = {"six_constvel_six_p130_full_20261126_090545"}   # 11/26 開機後第一次（冷機）
FIT = tuple(hx.FIT_SPEEDS)                                  # 0.05～0.20
ALL = tuple(hx.CURVE_SPEEDS)                                # 九檔
LOW_RANGE = {1: (0.01, 0.08), 3: (0.02, 0.08), 4: (0.01, 0.08)}
ALPHAS = np.round(np.arange(0.20, 1.0001, 0.02), 2)
OUT_ROOT_DEFAULT = r"F:\cluade_code\ur5\model_compare"


# ------------------------------------------------------------ 段落
def extract_segments(path, run_id):
    cols = ["timestamp"] + [f"{k}_{j}" for j in range(6)
                            for k in ("actual_q", "actual_qd", "target_qd", "actual_current", "joint_temp")]
    df = pd.read_csv(path, usecols=lambda c: c in cols)
    t = df["timestamp"].to_numpy(float)
    win = cf.window_bounds(cf.SIX_POSE_DEG)
    rows = []
    for j in range(6):
        q = np.degrees(df[f"actual_q_{j}"].to_numpy(float))
        qd = df[f"actual_qd_{j}"].to_numpy(float)
        tqd = df[f"target_qd_{j}"].to_numpy(float)
        cur = df[f"actual_current_{j}"].to_numpy(float)
        T = df[f"joint_temp_{j}"].to_numpy(float) if f"joint_temp_{j}" in df else np.full(len(df), np.nan)
        T = np.where(np.isfinite(T) & (T >= hx.TEMP_MIN_VALID_C), T, np.nan)
        lo, hi = win[j]
        in_win = (q >= lo) & (q <= hi)
        for d in (+1, -1):
            for v in ALL:
                idx = np.where((np.abs(tqd - d * v) < 1e-4) & in_win)[0]
                if len(idx) == 0:
                    continue
                for r in np.split(idx, np.where(np.diff(idx) != 1)[0] + 1):
                    if len(r) < 10:                      # 同 analyze_angle_window
                        continue
                    rows.append(dict(run=run_id, day=run_id.split("_")[-2], joint=j, d=d, v=v,
                                     qd=float(np.mean(qd[r])), tau=float(np.mean(cur[r])) * cf.K_AXIS[j],
                                     T=float(np.nanmean(T[r])) if np.isfinite(T[r]).any() else np.nan,
                                     n=len(r), t0=float(t[r[0]])))
    return rows


def load_segments(data_root, out_root, refresh):
    cache = os.path.join(out_root, "segments_cache.csv")
    runs = [r for r in hx.find_runs(data_root) if r["run_id"] not in EXCLUDE]
    if os.path.isfile(cache) and not refresh:
        seg = pd.read_csv(cache, dtype={"day": str})
        if set(seg["run"]) == {r["run_id"] for r in runs}:
            return seg, runs
    rows = []
    for r in runs:
        print(f"  抽段落：{r['run_id']}")
        rows += extract_segments(r["path"], r["run_id"])
    seg = pd.DataFrame(rows)
    os.makedirs(out_root, exist_ok=True)
    seg.to_csv(cache, index=False)
    return seg, runs


# ------------------------------------------------------------ 回歸
def fit_dir(cols, y, d, w=None):
    """τ = Σ bᵢ·colᵢ + C·d（各欄已帶方向）。回傳 (係數 [b…, C], 殘差)。"""
    X = np.column_stack(list(cols) + [np.full(len(y), float(d))])
    if w is not None:
        sw = np.sqrt(w)
        coef, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    else:
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    return coef, y - X @ coef


def fit_run(g, speeds, xkind, alpha=1.0, weights=None, quad=False):
    """
    一次 × 一軸的段落 g → dict(B, B2, Tc, T, rms, sse)。xkind = 'qd'（實際）或 'cmd'（指令）。
    quad = True：Madsen 等（2020）的速度項 τ = B·v − B2·|v|·v + C（B2 > 0 時曲線往下彎），回傳的 B2 照這個正負號。
    """
    out, res_all, temps, ns = {}, [], [], []
    for d in (+1, -1):
        s = g[(g["d"] == d) & g["v"].round(6).isin([round(v, 6) for v in speeds])]
        if s["v"].nunique() < (3 if quad else 2):
            return None
        x = s["qd"].to_numpy() if xkind == "qd" else d * s["v"].to_numpy() ** alpha
        cols = [x, -np.abs(x) * x] if quad else [x]
        w = None if weights is None else s["v"].round(6).map(weights).to_numpy(float)
        coef, res = fit_dir(cols, s["tau"].to_numpy(), d, w)
        out[d] = coef
        res_all.append(res)
        temps += list(s["T"] * s["n"])
        ns += list(s["n"])
    res = np.concatenate(res_all)
    T = np.nansum(temps) / np.sum(ns)
    avg = 0.5 * (out[1] + out[-1])
    return dict(B=avg[0], B2=avg[1] if quad else 0.0, Tc=avg[-1], T=T,
                rms=float(np.sqrt(np.mean(res ** 2))), sse=float(np.sum(res ** 2)))


def tau20(g):
    """τ_f(0.20)：第 k 個正轉段配第 k 個反轉段（同 health_index.pair_friction）。回傳 (τ_f, 溫度)。"""
    pos = g[(g["d"] > 0) & (np.abs(g["v"] - hx.HIGH_SPEED) < 1e-9)].sort_values("t0")
    neg = g[(g["d"] < 0) & (np.abs(g["v"] - hx.HIGH_SPEED) < 1e-9)].sort_values("t0")
    m = min(len(pos), len(neg))
    if m == 0:
        return np.nan, np.nan
    f = 0.5 * (pos["tau"].to_numpy()[:m] - neg["tau"].to_numpy()[:m])
    both = pd.concat([pos.iloc[:m], neg.iloc[:m]])
    return float(f.mean()), float(np.nansum(both["T"] * both["n"]) / both["n"].sum())


def level_weights(seg, j):
    """每檔權重 = 1 / 同日重複之間的變異（段平均力矩，依 方向、升降趟順序 對齊後，三天合併）。"""
    s = seg[seg["joint"] == j].copy()
    s["k"] = s.sort_values("t0").groupby(["run", "d", "v"]).cumcount()
    w = {}
    for v, gv in s.groupby(s["v"].round(6)):
        num = den = 0.0
        for _, gg in gv.groupby(["day", "d", "k"]):
            if len(gg) >= 2:
                num += np.sum((gg["tau"] - gg["tau"].mean()) ** 2)
                den += len(gg) - 1
        w[v] = 1.0 / (num / den) if den and num > 0 else np.nan
    return w


# ------------------------------------------------------------ 指標
def stats(vals_by_day):
    """{day: [值…]} → (總平均, 同日 CV%, 跨天 MDC%)。同 health_index.baseline_table。"""
    days = sorted(vals_by_day)
    means = np.array([np.mean(vals_by_day[d]) for d in days])
    mean = float(np.mean(means))
    multi = [np.asarray(vals_by_day[d]) for d in days if len(vals_by_day[d]) >= 2]
    dof = sum(len(a) - 1 for a in multi)
    s_w = math.sqrt(sum((len(a) - 1) * a.var(ddof=1) for a in multi) / dof) if dof else np.nan
    n = len(days)
    s_day = float(means.std(ddof=1)) if n >= 2 else np.nan
    mdc = hx.t975(n - 1) * s_day * math.sqrt(1 + 1 / n) if n >= 2 else np.nan
    return mean, 100 * s_w / abs(mean), 100 * mdc / abs(mean)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-root", default=hx.default_data_root())
    ap.add_argument("--out-root", default=OUT_ROOT_DEFAULT)
    ap.add_argument("--refresh", action="store_true")
    a = ap.parse_args(argv)
    seg, runs = load_segments(a.data_root, a.out_root, a.refresh)
    out_dir = os.path.join(a.out_root, f"compare_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out_dir, exist_ok=True)
    seg["day"] = seg["day"].astype(str)
    run_day = seg.groupby("run")["day"].first().to_dict()
    print(f"{len(run_day)} 次、{len(seg)} 段；天：{sorted(set(run_day.values()))}")

    rec = []        # 每次 × 軸 × 做法 的原始值
    notes = []
    alpha_best, rms_info, wts = {}, {}, {}
    for j in range(6):
        sj = seg[seg["joint"] == j]
        # M2 的 α：全部資料合併
        sse = {al: sum(fit_run(g, ALL, "cmd", al)["sse"] for _, g in sj.groupby("run")) for al in ALPHAS}
        alpha_best[j] = float(min(sse, key=sse.get))
        wts[j] = level_weights(seg, j)
        for run, g in sj.groupby("run"):
            day = run_day[run]
            fits = {"M0": fit_run(g, FIT, "qd"), "M1": fit_run(g, FIT, "cmd"),
                    "M2": fit_run(g, ALL, "cmd", alpha_best[j]),
                    "M3": fit_run(g, FIT, "cmd", weights=wts[j]),
                    "M5": fit_run(g, ALL, "cmd", quad=True)}
            for m, f in fits.items():
                rec.append(dict(method=m, joint=j, run=run, day=day, B=f["B"], B2=f["B2"], Tc=f["Tc"], T=f["T"],
                                rms=f["rms"]))
            rec.append(dict(method="M2", joint=j, run=run, day=day, quantity="tau_hat20",
                            value=fits["M2"]["Tc"] + fits["M2"]["B"] * 0.20 ** alpha_best[j]))
            # 溫度只換算黏滯項（Madsen 2020）：τ(0.20) = Tc（不換算）+ 黏滯項（用 B 的係數換算）
            kB = hx.TEMP_COEF["B"][j]
            for m, visc in (("M1", fits["M1"]["B"] * 0.20),
                            ("M5", fits["M5"]["B"] * 0.20 - fits["M5"]["B2"] * 0.04)):
                f = fits[m]
                rec.append(dict(method=m, joint=j, run=run, day=day, quantity="tau20_visc_only",
                                value=f["Tc"] + hx.compensate(visc, f["T"], kB)))
                rec.append(dict(method=m, joint=j, run=run, day=day, quantity="tau_hat20_raw",
                                value=f["Tc"] + visc))
            t20, T20 = tau20(g)
            rec.append(dict(method="direct", joint=j, run=run, day=day, quantity="tau20", value=t20, T=T20))
            # M1 只用 0.05～0.20 時，在九檔上的殘差（看曲線彎曲）
            m1all = fit_run(g, ALL, "cmd")
            rms_info.setdefault(j, []).append((fits["M1"]["rms"], m1all["rms"], fits["M2"]["rms"], fits["M5"]["rms"]))
            if j in LOW_RANGE:
                lo = [v for v in ALL if LOW_RANGE[j][0] - 1e-9 <= v <= LOW_RANGE[j][1] + 1e-9]
                for m, kw in (("M1", dict(xkind="cmd")), ("M2", dict(xkind="cmd", alpha=alpha_best[j])),
                              ("M5", dict(xkind="cmd", quad=True))):
                    bl = fit_run(g, lo, **kw)["B"]
                    bh = fit_run(g, FIT, **kw)["B"]
                    rec.append(dict(method=m, joint=j, run=run, day=day, quantity="B_low_over_high", value=bl / bh))
    raw = pd.DataFrame(rec)

    # 核對 M0 = health_index
    recs = sorted(glob.glob(os.path.join(a.data_root, "health", "health_*", "health_record.csv")))
    if recs:
        hr = pd.read_csv(recs[-1])
        m0 = raw[(raw["method"] == "M0") & raw["B"].notna()]
        mg = m0.merge(hr[["run_id", "joint", "B", "Tc"]], left_on=["run", "joint"], right_on=["run_id", "joint"],
                      suffixes=("", "_hx"))
        dB = float(np.nanmax(np.abs(mg["B"] / mg["B_hx"] - 1))) * 100
        dT = float(np.nanmax(np.abs(mg["Tc"] / mg["Tc_hx"] - 1))) * 100
        notes.append(f"核對：M0 和 health_index（{os.path.basename(os.path.dirname(recs[-1]))}）比，"
                     f"{len(mg)} 筆，B 最大差 {dB:.4f}%、Tc 最大差 {dT:.4f}%")

    # 指標
    long = []
    def add(method, j, qty, sub):
        vals = {}
        for _, r in sub.iterrows():
            if np.isfinite(r["val"]):
                vals.setdefault(r["day"], []).append(r["val"])
        if len(vals) < 2:
            return
        mean, cv, mdc = stats(vals)
        long.extend([dict(method=method, joint=j, quantity=qty, metric=k, value=v)
                     for k, v in (("mean", mean), ("cv_within_pct", cv), ("mdc_pct", mdc))])

    for j in range(6):
        for m in ("M0", "M1", "M2", "M3", "M5"):
            sub = raw[(raw["method"] == m) & (raw["joint"] == j) & raw["B"].notna()]
            for qty in ("Tc", "B"):
                k = hx.TEMP_COEF["Tc" if qty == "Tc" else "B"][j]
                for kn, kk in (("k", k), ("k/2", k / 2), ("0", 0.0)):
                    if m in ("M2", "M3") and kn != "k" or m == "M5" and kn == "k/2":
                        continue
                    s = sub.assign(val=[hx.compensate(x, T, kk) for x, T in zip(sub[qty], sub["T"])])
                    add(m, j, f"{qty}[{kn}]", s)
        s = raw[(raw["method"] == "M2") & (raw["joint"] == j) & (raw.get("quantity") == "tau_hat20")]
        add("M2", j, "tau_hat20[raw]", s.assign(val=s["value"]))
        for m in ("M1", "M5"):
            for q, name in (("tau20_visc_only", "tau20_visc_only"), ("tau_hat20_raw", "tau_hat20[raw]")):
                s = raw[(raw["method"] == m) & (raw["joint"] == j) & (raw.get("quantity") == q)]
                add(m, j, name, s.assign(val=s["value"]))
        s = raw[(raw["method"] == "direct") & (raw["joint"] == j) & (raw.get("quantity") == "tau20")]
        k = hx.TEMP_COEF["tau20"][j]
        for kn, kk in (("k", k), ("k/2", k / 2), ("0", 0.0)):
            add("direct", j, f"tau20[{kn}]", s.assign(val=[hx.compensate(x, T, kk) for x, T in zip(s["value"], s["T"])]))
        for m in ("M1", "M2", "M5"):
            s = raw[(raw["method"] == m) & (raw["joint"] == j) & (raw.get("quantity") == "B_low_over_high")]
            if len(s):
                long += [dict(method=m, joint=j, quantity="B_low_over_high", metric=k, value=f(s["value"]))
                         for k, f in (("mean", np.mean), ("min", np.min), ("max", np.max))]
        r = np.array(rms_info[j])
        long += [dict(method="M1", joint=j, quantity="rms_fit5", metric="mean", value=r[:, 0].mean()),
                 dict(method="M1", joint=j, quantity="rms_all9_linear", metric="mean", value=r[:, 1].mean()),
                 dict(method="M2", joint=j, quantity="rms_all9", metric="mean", value=r[:, 2].mean()),
                 dict(method="M5", joint=j, quantity="rms_all9", metric="mean", value=r[:, 3].mean()),
                 dict(method="M2", joint=j, quantity="alpha", metric="value", value=alpha_best[j])]
        for v, w in wts[j].items():
            long.append(dict(method="M3", joint=j, quantity=f"weight_{v:g}", metric="value", value=w))
    res = pd.DataFrame(long)
    res.to_csv(os.path.join(out_dir, "results.csv"), index=False, encoding="utf-8-sig")
    raw.to_csv(os.path.join(out_dir, "per_run.csv"), index=False, encoding="utf-8-sig")

    # summary
    def pivot(qtys, metric):
        s = res[(res["metric"] == metric) & res["quantity"].isin(qtys)]
        s = s.assign(col=s["method"] + " " + s["quantity"])
        return s.pivot_table(index="joint", columns="col", values="value").round(2)
    lines = [f"# 摩擦鑑別做法比較（{len(run_day)} 次、{len(set(run_day.values()))} 天）", ""] + [f"- {n}" for n in notes]
    lines += ["", f"- M2 的 α：" + "、".join(f"J{j} {alpha_best[j]:.2f}" for j in range(6)), ""]
    for title, qtys in (("Tc", ["Tc[k]", "Tc[k/2]", "Tc[0]"]), ("B", ["B[k]", "B[k/2]", "B[0]"]),
                        ("τ_f(0.20)", ["tau20[k]", "tau20[k/2]", "tau20[0]", "tau_hat20[raw]", "tau20_visc_only"])):
        for metric, name in (("cv_within_pct", "同日 CV%"), ("mdc_pct", "跨天 MDC%")):
            lines += [f"## {title}：{name}", "", pivot(qtys, metric).to_markdown(), ""]
    s = res[res["quantity"] == "B_low_over_high"].pivot_table(index="joint", columns=["method", "metric"], values="value")
    lines += ["## 速度範圍一致性：低速段 B ÷ 0.05～0.20 的 B（1 = 一致）", "", s.round(2).to_markdown(), ""]
    s = res[res["quantity"].str.startswith("rms")].pivot_table(index="joint", columns=["method", "quantity"], values="value")
    lines += ["## 殘差均方根 [N·m]", "", s.round(4).to_markdown(), ""]
    text = "\n".join(lines)
    with open(os.path.join(out_dir, "summary.md"), "w", encoding="utf-8") as f:
        f.write(text)
    print(text)
    print(f"\n輸出：{out_dir}")


if __name__ == "__main__":
    main()
