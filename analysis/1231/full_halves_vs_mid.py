"""
Tc 跳動測試：FULL 前半（升速 0.005→0.20）、後半（降速 0.20→0.005）和前後 MID 連跑的比較

摩擦 tau_f = (正轉 − 反轉)/2（重力相消），取 MID 也有的三個速度 0.02、0.05、0.12 rad/s，不換算溫度。
依時間列出每一段：FULL 前半、FULL 後半、每組 MID（各輪平均與輪間最大偏差），再算三種差：
  前半 − 前一組 MID ：還沒跑過 0.20 時就變了嗎
  後半 − 前半       ：跑過 0.20 之後變了多少
  後一組 MID − 後半 ：之後有沒有降回來
溫度是該速度那幾段（MID 為整輪）的關節溫度平均。上機前訂的門檻：1% 以內算沒變、2% 以上算有變。

用法：python analysis/1231/full_halves_vs_mid.py <data_MMDD>
輸出：<data_MMDD>/analysis/full_halves_<時間>/ 的 csv 與圖
"""
import glob
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
from constvel_fit import K_AXIS, SIX_POSE_DEG, window_bounds  # noqa: E402

V = (0.02, 0.05, 0.12)
WIN = window_bounds(SIX_POSE_DEG)


def one(path):
    """回傳 [(軸, 速度, 第幾趟, tau_f, 溫度, 該趟中點相對檔案開頭的分鐘)]"""
    use = ["timestamp"] + [f"{n}_{j}" for j in range(6) for n in ("actual_q", "actual_current", "target_qd", "joint_temp")]
    d = pd.read_csv(path, usecols=use)
    t = d["timestamp"].to_numpy()
    out = []
    for j in range(6):
        q, tq = np.degrees(d[f"actual_q_{j}"].to_numpy()), d[f"target_qd_{j}"].to_numpy()
        tau, T = d[f"actual_current_{j}"].to_numpy() * K_AXIS[j], d[f"joint_temp_{j}"].to_numpy()
        w = (q >= WIN[j][0]) & (q <= WIN[j][1])
        for v in V:
            seg = []
            for s in (1, -1):
                k = np.where(w & (np.abs(tq - s * v) < 1e-4))[0]
                seg.append([r for r in np.split(k, np.where(np.diff(k) != 1)[0] + 1) if len(r) >= 10])
            if len(seg[0]) != len(seg[1]) or not seg[0]:
                raise SystemExit(f"{os.path.basename(path)} J{j} {v}: 正反段數 {len(seg[0])}/{len(seg[1])}")
            for i, (a, b) in enumerate(zip(*seg)):
                r = np.r_[a, b]
                out.append((j, v, i, (tau[a].mean() - tau[b].mean()) / 2, T[r].mean(), (t[r].mean() - t[0]) / 60))
    return out


def stamp(p):
    return datetime.strptime(re.search(r"(\d{8}_\d{6})\.csv$", p).group(1), "%Y%m%d_%H%M%S")


def main():
    root = sys.argv[1]
    full = sorted(glob.glob(os.path.join(root, "SIX", "six_constvel_six_*_full_*", "*.csv")))
    grp = sorted(glob.glob(os.path.join(root, "TCJUMP", "six_repeat_mid_*")))
    files = [("FULL", i + 1, p) for i, p in enumerate(full)]
    files += [("MID", i + 1, p) for i, g in enumerate(grp) for p in sorted(glob.glob(os.path.join(g, "*", "*.csv")))]
    with ProcessPoolExecutor(5) as ex:
        res = list(ex.map(one, [f[2] for f in files]))
    t00 = min(stamp(f[2]) for f in files)
    rows = []
    for (kind, n, p), rr in zip(files, res):
        npass = max(r[2] for r in rr) + 1
        if npass != (2 if kind == "FULL" else 1):
            print(f"[注意] {os.path.basename(p)} 每個速度 {npass} 趟")
        for j, v, i, f, T, tm in rr:
            name = f"FULL#{n} " + ("前半" if i == 0 else "後半") if kind == "FULL" else f"MID {chr(64 + n)}"
            rows.append(dict(seg=name, kind=kind, n=n, half=i if kind == "FULL" else -1, joint=j, v=v, f=f, T=T,
                             t=(stamp(p) - t00).total_seconds() / 60 + tm, file=os.path.basename(p)))
    D = pd.DataFrame(rows)
    order = D.groupby("seg").t.mean().sort_values().index.tolist()
    M = D.groupby(["seg", "joint", "v"]).agg(f=("f", "mean"), T=("T", "mean"), lo=("f", "min"), hi=("f", "max")).reset_index()
    out = os.path.join(root, "analysis", f"full_halves_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out)
    D.to_csv(os.path.join(out, "segments.csv"), index=False, encoding="utf-8-sig")
    g = lambda s, j, v: M[(M.seg == s) & (M.joint == j) & (M.v == v)].iloc[0]
    for j in (1, 2, 0, 3, 4, 5):
        print(f"\nJ{j}   摩擦 [N·m]（MID 括號內是輪間最大偏差 %）")
        for s in order:
            x = [g(s, j, v) for v in V]
            print(f"  {s:<9} T {x[1]['T']:.2f} | " + "  ".join(
                f"{v:.2f}: {r['f']:.3f}" + (f" ({100 * max(r['hi'] - r['f'], r['f'] - r['lo']) / r['f']:.1f})" if s.startswith("MID") else "")
                for v, r in zip(V, x)))
        for a, b in zip(order[:-1], order[1:]):
            print(f"    {b} − {a}".ljust(34) + "  ".join(f"{100 * (g(b, j, v)['f'] / g(a, j, v)['f'] - 1):+5.1f}%" for v in V)
                  + f"   ΔT {g(b, j, 0.05)['T'] - g(a, j, 0.05)['T']:+.2f}")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(14, 6.5), sharex=True)
    for r, j in enumerate((1, 2)):
        for c, v in enumerate(V):
            a, x = ax[r, c], D[(D.joint == j) & (D.v == v)].sort_values("t")
            ref = x[x.kind == "MID"].f.mean()
            for kind, h, mk, col, lab in (("MID", -1, "o", "0.45", "MID"), ("FULL", 0, "^", "C0", "FULL first half"),
                                          ("FULL", 1, "v", "C3", "FULL second half")):
                y = x[(x.kind == kind) & (x.half == h)]
                a.plot(y.t, 100 * (y.f / ref - 1), mk, color=col, label=lab, ms=7)
            a.axhline(0, color="0.7", lw=0.8); a.grid(alpha=0.3); a.set_ylim(-6, 6)
            if r == 0:
                a.set_title(f"{v:.2f} rad/s")
            if c == 0:
                a.set_ylabel(f"J{j} friction vs MID mean [%]")
            if r == 1:
                a.set_xlabel("Time [min]")
    ax[0, 0].legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "full_halves.png"), dpi=130)
    print("\n輸出：", out)


if __name__ == "__main__":
    main()