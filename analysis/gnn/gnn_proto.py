"""GNN 雛形（國科會計畫第二年 PI-GAT 的概念驗證，本機 CPU 版）。

問題設定：用健康資料學「正常時每個關節該吃多少電流」，換一天的資料時看殘差。
- 節點：J0～J5 六個關節；邊：照機械連接的鏈 J0-J1-J2-J3-J4-J5。
- 輸入（每個節點）：sin q、cos q、qd、target_qdd、溫度、target_qd 的方向（＋可選 target_moment），
  加上關節編號（one-hot）。輸出：該關節的電流。電流本身不當輸入，所以一軸的摩擦變化只會出現在那一軸的殘差。
- 對照組：線性回歸（各軸分開）、各軸獨立 MLP（同樣的網路但不傳訊息）、全連接 MLP（六軸特徵全部串起來，不用圖）。
  「＋物理」表示多給控制器的模型力矩 target_moment（控制器用自己的動力學模型算的，不是量測值）。
- 驗證：留一天（leave-one-day-out），用其他天訓練、預測沒看過的那一天。
- 偵測統計量：每個檢查單位（一次六軸、一批暖機、一次取放）、每軸的
  s = mean(殘差 × sign(target_qd))，只取有在動的窗口；換算成「等效庫倫摩擦變化 %」＝ s / (Tc/k_axis)。
  健康時 s 應該在 0 附近，它的散布決定能偵測多小的摩擦變化。
- 模擬故障：在沒看過的那一天，把某一軸的電流加上 α·(Tc/k_axis)·sign(target_qd)（摩擦變大 α），
  看是否超過門檻（3 × 健康時的 RMS）、能不能指出是哪一軸。

用法：python analysis/gnn/gnn_proto.py [dataset.npz] [--epochs 30] [--seeds 1]
輸出：F:/cluade_code/ur5/gnn/run_<時間戳>/（CSV、圖檔用英文檔名）。
"""
import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn

ROOT = Path(os.environ.get("UR5_DATA_ROOT", r"F:\cluade_code\ur5"))   # Colab 上設成雲端硬碟裡的資料夾
MOVE_EPS = 0.003            # rad/s，|target_qd| 大於這個才算在動
ALPHAS = (2, 5, 10, 20, 30)  # 模擬的摩擦變化 %
THR_K = 3.0
CHAIN = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5)]
MODELS = ("linear+phys", "indep", "indep+phys", "fullmlp", "gnn", "gnn+phys")


# ---------------------------------------------------------------- 資料
def latest(pattern):
    c = sorted(ROOT.glob(pattern))
    if not c:
        raise SystemExit(f"找不到 {ROOT / pattern}")
    return c[-1]


def friction_current():
    """各軸庫倫摩擦對應的電流 [A] = 最近一次健康指標各次合格量測的 Tc / k_axis 平均。"""
    rec = pd.read_csv(latest("health/health_*/health_record.csv"))
    rec = rec[rec["eligible"].astype(str).str.lower().isin(["true", "1"])]
    # k_axis 欄是整組六軸的換算比例，例如 "10.8/12.03/12.1/9.31/9.31/9.31"，取該軸那一個
    k = [float(s.split("/")[int(j)]) for s, j in zip(rec["k_axis"].astype(str), rec["joint"])]
    f = (rec["Tc"] / np.array(k)).groupby(rec["joint"]).mean()
    return np.array([f[j] for j in range(6)], dtype=np.float64)


def node_features(X, phys):
    q, qd, tqd, tqdd, temp, tmom = (X[..., k] for k in range(6))
    cont = [np.sin(q), np.cos(q), qd, tqdd, temp]
    if phys:
        cont.append(tmom)
    sgn = np.sign(tqd) * (np.abs(tqd) > MOVE_EPS)
    return np.stack(cont, axis=-1).astype(np.float32), sgn.astype(np.float32)


class Scaler:
    def fit(self, cont, y):
        self.cm, self.cs = cont.mean(0), cont.std(0) + 1e-6       # [6, C]
        self.ym, self.ys = y.mean(0), y.std(0) + 1e-6             # [6]
        return self

    def x(self, cont, sgn):
        n = len(cont)
        onehot = np.broadcast_to(np.eye(6, dtype=np.float32), (n, 6, 6))
        return np.concatenate([(cont - self.cm) / self.cs, sgn[..., None], onehot], axis=-1)


# ---------------------------------------------------------------- 模型
class NodeNet(nn.Module):
    """同一個網路套在每個節點上；adj=None 時不傳訊息（各軸獨立），否則照鏈狀圖傳 L 次。"""

    def __init__(self, fin, adj=None, h=64, layers=3):
        super().__init__()
        self.enc = nn.Sequential(nn.Linear(fin, h), nn.SiLU(), nn.Linear(h, h))
        self.mp = nn.ModuleList(nn.Sequential(nn.Linear(2 * h, h), nn.SiLU(), nn.Linear(h, h))
                                for _ in range(layers))
        self.norm = nn.ModuleList(nn.LayerNorm(h) for _ in range(layers))
        self.head = nn.Sequential(nn.Linear(h, h), nn.SiLU(), nn.Linear(h, 1))
        a = torch.zeros(6, 6)
        if adj is not None:
            for i, j in adj:
                a[i, j] = a[j, i] = 1.0
            a = a / a.sum(1, keepdim=True)
        self.register_buffer("A", a)

    def forward(self, x):
        h = self.enc(x)
        for f, nrm in zip(self.mp, self.norm):
            m = torch.einsum("ij,bjf->bif", self.A, h)       # 鄰居平均（獨立版 A=0，m=0）
            h = nrm(h + f(torch.cat([h, m], dim=-1)))
        return self.head(h).squeeze(-1)


class FullMLP(nn.Module):
    def __init__(self, fin, h=256):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(6 * fin, h), nn.SiLU(), nn.Linear(h, h), nn.SiLU(),
                                 nn.Linear(h, h), nn.SiLU(), nn.Linear(h, 6))

    def forward(self, x):
        return self.net(x.flatten(1))


def build(name, fin):
    if name.startswith("gnn"):
        return NodeNet(fin, CHAIN)
    if name.startswith("indep"):
        return NodeNet(fin, None)
    return FullMLP(fin)


def train_torch(name, xtr, ytr, epochs, seed):
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = build(name, xtr.shape[-1])
    opt = torch.optim.AdamW(model.parameters(), lr=2e-3, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, epochs)
    xt, yt = torch.from_numpy(xtr), torch.from_numpy(ytr)
    n, bs = len(xt), 1024
    for ep in range(epochs):
        perm = torch.randperm(n)
        tot = 0.0
        model.train()
        for i in range(0, n, bs):
            b = perm[i:i + bs]
            loss = nn.functional.mse_loss(model(xt[b]), yt[b])
            opt.zero_grad()
            loss.backward()
            opt.step()
            tot += loss.item() * len(b)
        sched.step()
    model.eval()
    return model, tot / n


def predict_torch(model, x):
    with torch.no_grad():
        return torch.cat([model(torch.from_numpy(x[i:i + 8192])) for i in range(0, len(x), 8192)]).numpy()


def linear_fit_predict(ctr, str_, ytr, cte, ste):
    """各軸分開的最小平方：[1, sign, 連續特徵…]。"""
    pred = np.empty((len(cte), 6), dtype=np.float64)
    for j in range(6):
        A = np.column_stack([np.ones(len(ctr)), str_[:, j], ctr[:, j, :]])
        coef, *_ = np.linalg.lstsq(A, ytr[:, j], rcond=None)
        B = np.column_stack([np.ones(len(cte)), ste[:, j], cte[:, j, :]])
        pred[:, j] = B @ coef
    return pred


# ---------------------------------------------------------------- 主程式
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset", nargs="?")
    ap.add_argument("--epochs", type=int, default=30)
    ap.add_argument("--seeds", type=int, default=1)
    args = ap.parse_args()
    torch.set_num_threads(max(1, torch.get_num_threads()))

    path = Path(args.dataset) if args.dataset else latest("gnn/dataset_*.npz")
    d = np.load(path, allow_pickle=False)
    X, Y, C = d["X"], d["Y"].astype(np.float64), d["check"]
    checks = pd.DataFrame(json.loads(str(d["checks"])))
    day = checks["day"].to_numpy()[C]
    days = sorted(checks["day"].unique())
    F = friction_current()
    print(f"資料 {path.name}：{len(X)} 筆、{len(checks)} 個檢查單位、天 {days}")
    print("各軸摩擦電流 Tc/k_axis [A]：", np.round(F, 3))

    out = ROOT / "gnn" / f"run_{time.strftime('%Y%m%d_%H%M%S')}"
    out.mkdir(parents=True)
    tqd = X[..., 2]
    moving = np.abs(tqd) > MOVE_EPS
    sgn_all = np.sign(tqd) * moving

    pred_rows, stat_rows = [], []
    for seed in range(args.seeds):
        for test_day in days:
            tr, te = day != test_day, day == test_day
            for name in MODELS:
                t0 = time.time()
                phys = name.endswith("+phys")
                cont, sgn = node_features(X, phys)
                if name.startswith("linear"):
                    pred = linear_fit_predict(cont[tr], sgn[tr], Y[tr], cont[te], sgn[te])
                    loss = float("nan")
                else:
                    sc = Scaler().fit(cont[tr], Y[tr])
                    xtr, xte = sc.x(cont[tr], sgn[tr]), sc.x(cont[te], sgn[te])
                    ytr = ((Y[tr] - sc.ym) / sc.ys).astype(np.float32)
                    model, loss = train_torch(name, xtr, ytr, args.epochs, seed)
                    pred = predict_torch(model, xte) * sc.ys + sc.ym
                res = Y[te] - pred                                     # [n_te, 6] A
                cte = C[te]
                for kind in ("SIX", "WARMUP", "PICK"):
                    mk = checks["kind"].to_numpy()[cte] == kind
                    if not mk.any():
                        continue
                    for j in range(6):
                        rm = np.sqrt(np.mean(res[mk, j] ** 2))
                        pred_rows.append({"seed": seed, "test_day": test_day, "model": name, "kind": kind,
                                          "joint": j, "rmse_A": rm, "rmse_pctF": 100 * rm / F[j]})
                for ci in np.unique(cte):
                    m = cte == ci
                    for j in range(6):
                        mv = moving[te][m, j]
                        if mv.sum() < 20:
                            continue
                        s = np.mean(res[m, j][mv] * sgn_all[te][m, j][mv])
                        stat_rows.append({"seed": seed, "test_day": test_day, "model": name,
                                          "check": int(ci), "kind": checks.at[ci, "kind"],
                                          "run": checks.at[ci, "run"], "file": checks.at[ci, "file"],
                                          "joint": j, "s_pct": 100 * s / F[j], "n_moving": int(mv.sum())})
                print(f"seed {seed} 測試 {test_day} {name:12s} 訓練損失 {loss:.4f}  {time.time() - t0:5.1f} 秒",
                      flush=True)

    P = pd.DataFrame(pred_rows)
    S = pd.DataFrame(stat_rows)
    P.to_csv(out / "pred_error.csv", index=False)
    S.to_csv(out / "check_stats.csv", index=False)

    # 健康時偵測統計量的 RMS（含每天的偏差）→ 門檻 → 最小可偵測摩擦變化
    rms = (S.groupby(["seed", "model", "kind", "joint"])["s_pct"]
           .apply(lambda v: np.sqrt(np.mean(v ** 2))).rename("rms_pct").reset_index())
    rms["min_detect_pct"] = THR_K * rms["rms_pct"]
    rms.to_csv(out / "healthy_rms.csv", index=False)

    # 模擬故障：在每個檢查單位的某一軸加 α%，看偵測到且指對的比例
    loc_rows = []
    for (seed, model, kind), g in S.groupby(["seed", "model", "kind"]):
        r = rms[(rms.seed == seed) & (rms.model == model) & (rms.kind == kind)].set_index("joint")["rms_pct"]
        wide = g.pivot_table(index=["test_day", "check"], columns="joint", values="s_pct")
        wide = wide.dropna()
        for a in ALPHAS:
            hit = det = tot = 0
            for _, row in wide.iterrows():
                for k in range(6):
                    s = row.to_numpy(dtype=float).copy()
                    s[k] += a
                    z = np.abs(s / r.reindex(range(6)).to_numpy())
                    det_k = z[k] > THR_K
                    det += det_k
                    hit += det_k and int(np.argmax(z)) == k
                    tot += 1
            loc_rows.append({"seed": seed, "model": model, "kind": kind, "alpha_pct": a,
                             "detect_rate": det / tot, "localize_rate": hit / tot, "n": tot})
    L = pd.DataFrame(loc_rows)
    L.to_csv(out / "fault_localization.csv", index=False)

    # 印摘要
    pd.set_option("display.width", 220)
    print("\n== 沒看過的那一天，電流預測誤差 RMSE（% of 摩擦電流），各天平均 ==")
    print(P.groupby(["kind", "model", "joint"])["rmse_pctF"].mean().unstack("joint").round(1).to_string())
    print("\n== 健康時偵測統計量的 RMS（等效摩擦變化 %）；×3 就是最小可偵測變化 ==")
    print(rms.groupby(["kind", "model", "joint"])["rms_pct"].mean().unstack("joint").round(2).to_string())
    print("\n== 模擬故障：偵測到而且指對軸的比例 ==")
    print(L.groupby(["kind", "model", "alpha_pct"])["localize_rate"].mean().unstack("alpha_pct").round(2).to_string())

    plot(rms, L, out)
    print(f"\n輸出：{out}")


def plot(rms, L, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    kinds = [k for k in ("SIX", "PICK", "WARMUP") if k in set(rms.kind)]
    marks = {"SIX": ("o", "#2f6db5"), "PICK": ("s", "#e8711a"), "WARMUP": ("^", "#7a7a7a")}
    r = rms.groupby(["kind", "model", "joint"])["min_detect_pct"].mean().reset_index()
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5), sharex=True)
    xs = np.arange(len(MODELS))
    for j, ax in enumerate(axes.flat):
        for kind in kinds:
            v = r[(r.kind == kind) & (r.joint == j)].set_index("model").reindex(MODELS)["min_detect_pct"]
            mk, col = marks[kind]
            ax.plot(xs, v.to_numpy(), mk, color=col, ms=8, label=kind, alpha=0.85)
        ax.set_title(f"J{j}")
        ax.set_yscale("log")
        ax.grid(alpha=0.3, which="both")
        ax.set_xticks(xs, MODELS, rotation=35, ha="right")
        if j % 3 == 0:
            ax.set_ylabel("min detectable friction change [%]")
    axes.flat[0].legend()
    fig.suptitle("Smallest detectable friction increase (3 x healthy RMS, unseen day)")
    fig.tight_layout()
    fig.savefig(out / "min_detectable_by_model.png", dpi=150)
    plt.close(fig)

    g = L.groupby(["kind", "model", "alpha_pct"])["localize_rate"].mean().reset_index()
    fig, axes = plt.subplots(1, len(kinds), figsize=(5.5 * len(kinds), 4.5), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, kind in zip(axes, kinds):
        for name in MODELS:
            v = g[(g.kind == kind) & (g.model == name)]
            ax.plot(v.alpha_pct, v.localize_rate, "o-", label=name)
        ax.set_title(kind)
        ax.set_xlabel("injected friction increase [%]")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("detected and correct joint")
    axes[-1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "fault_localization_rate.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
