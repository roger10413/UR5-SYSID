# -*- coding: utf-8 -*-
"""
六軸定速 MID 連跑（TCJUMP）的分析：每一輪、每一軸、三個速度的摩擦力矩，看 Tc 有沒有突然跳一階。

摩擦 = (正轉窗口平均力矩 − 反轉窗口平均力矩)/2：重力和位置有關、正反轉相同，相減時消掉。
Tc、B 用每輪三個速度的摩擦直線回歸（|v| = 0.02、0.05、0.12 rad/s）。
跳動判斷：把每一輪切成「前、後」兩段，找前後平均差最大的切點，和去掉趨勢後輪間的散布比較（只供參考，不是檢定）。

用法：python analysis/1228/tcjump_repeat.py [TCJUMP 資料夾]
輸出：<資料夾>/../analysis/tcjump_<時間>/ 的 csv 與圖
"""
import glob
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "analysis", "lib"))
import constvel_fit as cf   # noqa: E402

DEFAULT = os.path.join(os.path.dirname(ROOT), "ur5", "data_1228", "TCJUMP")
SPEEDS = [0.02, 0.05, 0.12]
WIN = cf.window_bounds(cf.SIX_POSE_DEG)


def one(path):
    cols = [f"{n}_{j}" for j in range(6) for n in ("actual_q", "actual_current", "target_qd", "joint_temp")]
    D = pd.read_csv(path, usecols=cols)
    stamp = re.search(r"(\d{8}_\d{6})\.csv$", path).group(1)
    rows = []
    for j in range(6):
        q, tq = np.degrees(D[f"actual_q_{j}"].to_numpy()), D[f"target_qd_{j}"].to_numpy()
        tau = D[f"actual_current_{j}"].to_numpy() * cf.K_AXIS[j]
        lo, hi = WIN[j]
        m = {(d, v): tau[(np.abs(tq - d * v) < 1e-4) & (q >= lo) & (q <= hi)].mean() for d in (1, -1) for v in SPEEDS}
        f = [(m[1, v] - m[-1, v]) / 2 for v in SPEEDS]
        B, Tc = np.polyfit(SPEEDS, f, 1)
        rows.append(dict(stamp=stamp, joint=j, T=D[f"joint_temp_{j}"].mean(), Tc=Tc, B=B,
                         **{f"f{v:.2f}": x for v, x in zip(SPEEDS, f)}))
    return rows


def best_step(y):
    """回傳 (切點, 前後平均差, 輪間散布)。散布用相鄰差估計，不受單一跳動或緩慢趨勢影響。"""
    y = np.asarray(y, float)
    cand = [(abs(y[k:].mean() - y[:k].mean()), k) for k in range(2, len(y) - 1)]
    k = max(cand)[1]
    d = np.diff(y)
    return k, y[k:].mean() - y[:k].mean(), 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else DEFAULT
    files = sorted(glob.glob(os.path.join(src, "six_repeat_mid_*", "*", "*.csv")))
    if not files:
        print("找不到資料：", src); return
    with ProcessPoolExecutor(8) as ex:
        df = pd.DataFrame([r for rr in ex.map(one, files) for r in rr])
    df["run"] = df.stamp.rank(method="dense").astype(int)
    df["t_min"] = (pd.to_datetime(df.stamp, format="%Y%m%d_%H%M%S")
                   - pd.to_datetime(df.stamp.min(), format="%Y%m%d_%H%M%S")).dt.total_seconds() / 60
    out = os.path.join(os.path.dirname(src), "analysis", f"tcjump_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out)
    df.to_csv(os.path.join(out, "tcjump_runs.csv"), index=False)

    cols = ["T", "f0.02", "f0.05", "f0.12", "Tc", "B"]
    for j in range(3):
        print(f"\nJ{j}\n" + df[df.joint == j][["run", "stamp"] + cols].round(3).to_string(index=False))
    print("\n最大前後差（% 是相對平均；散布 = 輪間）")
    for j in range(6):
        g = df[df.joint == j].sort_values("run")
        s = []
        for c in ["f0.02", "f0.05", "f0.12", "Tc"]:
            k, d, sd = best_step(g[c])
            s.append(f"{c}: 第{k}輪後 {d:+.3f} ({100 * d / g[c].mean():+.1f}%) 散布 {sd:.3f}")
        print(f"J{j} 溫度 {g['T'].iloc[0]:.2f}→{g['T'].iloc[-1]:.2f} | " + " | ".join(s))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 4, figsize=(16, 9), sharex=True)
    for j in range(3):
        g = df[df.joint == j].sort_values("run")
        for i, c in enumerate(["f0.02", "f0.05", "f0.12", "Tc"]):
            a = ax[j, i]
            a.plot(g.run, 100 * (g[c] / g[c].mean() - 1), "o-", color=["C0", "C1", "C2", "k"][i])
            a.axhline(0, color="0.7", lw=0.8); a.set_ylim(-5, 5); a.grid(alpha=0.3)
            if j == 0:
                a.set_title("Tc" if c == "Tc" else f"Friction at {c[1:]} rad/s")
            if i == 0:
                a.set_ylabel(f"J{j}  change from mean [%]")
            if j == 2:
                a.set_xlabel("Run")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "tcjump_repeat.png"), dpi=130)
    print("\n輸出：", out)


if __name__ == "__main__":
    main()
