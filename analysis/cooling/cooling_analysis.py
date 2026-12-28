# -*- coding: utf-8 -*-
"""
冷卻測試分析：把「溫度」和「靜置後剛開始動」分開（只讀資料，不連手臂）。

流程：P0a、P0b（熱、剛動過）→ 通電靜置 → P1 → 關電靜置 → P2a、P2b。
每次短量測 = ident（CONSTVEL、MID）＋ warmup（QUICK），依時間順序一對一配對。

比較：
  P0b 對 P0a：短量測的跳動
  P1 對 P0  ：靜置效應（通電，溫度幾乎不變）
  P2a 對 P1 ：溫度效應，r = X2 / X1，k = (r - 1) / ((T2 - 30) - r (T1 - 30))，定義和 TEMP_COEF 相同
  P2b 對 P2a：靜置後的暫態
B、Tc 取自 warmup QUICK（0.05～0.20 rad/s 回歸）；τ_f 取自 ident MID（0.02、0.05、0.12 rad/s，正反轉差的一半）。
同時從當天每一次暖機 FULL 擬合 k，和冷卻算出來的對照。

用法：python analysis/cooling/cooling_analysis.py --day 1224 [--root F:/cluade_code/ur5]
      當天次數不同就用 --labels 依時間順序指定，例如 1228 的 P1 做了兩輪：--labels P0a,P0b,P1,P1b,P2a,P2b
輸出：<root>/data_<day>/analysis/cooling_<時間戳>/cooling_result.csv、cooling_vs_temperature.png
"""
import argparse
import glob
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import constvel_fit as cf  # noqa: E402

LABELS = ["P0a", "P0b", "P1", "P2a", "P2b"]
KNOWN = ["P0a", "P0b", "P1", "P1b", "P2a", "P2b"]
SPEEDS = [0.02, 0.05, 0.12]
TREF = 30.0
# 健康指標 hi-v2 現用的係數（%/°C），只拿來對照
K_USED = {"B": [-3.3, -4.3, -4.1], "Tc": [-0.69, -0.46, -1.23]}


def stamp(path):
    return os.path.basename(path)[-15:]


def load_history(folder):
    with open(os.path.join(folder, "warmup_history.json"), encoding="utf-8") as f:
        return json.load(f)["history"]


def find_pairs(day_dir):
    """回傳 [(ident 的 csv, warmup 資料夾)]；中止的 ident（沒有 summary.txt）不算。"""
    mids = [d for d in glob.glob(os.path.join(day_dir, "SIX", "six_constvel_*_mid_*"))
            if os.path.exists(os.path.join(d, "summary.txt"))]
    quick = glob.glob(os.path.join(day_dir, "WARMUP", "six_warmup_quick_*"))
    mids, quick = sorted(mids, key=stamp), sorted(quick, key=stamp)
    if len(mids) != len(quick):
        raise SystemExit(f"ident MID {len(mids)} 次、warmup QUICK {len(quick)} 次，數量不同，無法配對")
    out = []
    for i, (m, q) in enumerate(zip(mids, quick)):
        nxt = stamp(mids[i + 1]) if i + 1 < len(mids) else "99999999_999999"
        if not stamp(m) < stamp(q) < nxt:
            raise SystemExit(f"順序不對：{stamp(m)} 和 {stamp(q)} 不是同一次短量測")
        out.append((os.path.join(m, os.path.basename(m) + ".csv"), q))
    return out


def friction_levels(csv):
    """六軸在 SPEEDS 的 τ_f [Nm]，(6, 3)。"""
    win, out = cf.window_bounds(cf.SIX_POSE_DEG), []
    for j in range(6):
        lo, hi = win[j]
        side = []
        for sign in (1, -1):
            seg = cf._quiet(cf.analyze_angle_window, csv, j, cf.KT_OUT, sign, SPEEDS, lo, hi)["segments"]
            seg = sorted(seg, key=lambda s: abs(s["speed"]))
            if len(seg) != len(SPEEDS):
                raise SystemExit(f"{os.path.basename(csv)} J{j} 找到 {len(seg)} 段，應該是 {len(SPEEDS)} 段")
            side.append(np.array([s["tau_mean"] for s in seg]))
        out.append(np.abs(side[0] - side[1]) / 2 * cf.K_AXIS[j] / cf.KT_OUT)
    return np.array(out)


def k_from_ratio(x1, t1, x2, t2):
    r = x2 / x1
    return 100 * (r - 1) / ((t2 - TREF) - r * (t1 - TREF))


def k_from_warmup(t, y):
    a = np.c_[np.ones(len(t)), t - TREF]
    c, *_ = np.linalg.lstsq(a, y, rcond=None)
    e = y - a @ c
    se = np.sqrt(e @ e / (len(y) - 2) * np.linalg.inv(a.T @ a)[1, 1])
    return 100 * c[1] / c[0], 100 * se / c[0]


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--day", required=True)
    ap.add_argument("--root", default=r"F:\cluade_code\ur5")
    ap.add_argument("--labels", default=",".join(LABELS), help="依時間順序的短量測名稱，逗號分隔")
    a = ap.parse_args()
    labels = a.labels.split(",")
    if len(set(labels)) != len(labels) or not set(labels) <= set(KNOWN) or not {"P0a", "P0b"} <= set(labels):
        raise SystemExit(f"--labels 不能重複、必須有 P0a 和 P0b，且只能用 {', '.join(KNOWN)}")
    day_dir = os.path.join(a.root, f"data_{a.day}")
    pairs = find_pairs(day_dir)
    if len(pairs) > len(labels):
        raise SystemExit(f"找到 {len(pairs)} 次短量測，超過 {len(labels)} 次")

    with ProcessPoolExecutor(max_workers=len(pairs)) as ex:
        levels = list(ex.map(friction_levels, [csv for csv, _ in pairs]))
    P = {}
    for lab, (csv, q), tf in zip(labels, pairs, levels):
        h = load_history(q)[0]
        P[lab] = {"T": np.array(h["T"], float), "B": np.array(h["B"], float), "Tc": np.array(h["Tc"], float),
                  **{f"tauf_{v}": tf[:, i] for i, v in enumerate(SPEEDS)}}
        print(f"{lab:4s} {stamp(csv[:-4])}  T " + " / ".join(f"{x:.1f}" for x in P[lab]["T"]))
    P["P0"] = {k: (P["P0a"][k] + P["P0b"][k]) / 2 for k in P["P0a"]}

    items = ["B", "Tc"] + [f"tauf_{v}" for v in SPEEDS]
    comps = [c for c in (("P0b", "P0a"), ("P1", "P0"), ("P1b", "P1"), ("P2a", "P1"), ("P2b", "P1"), ("P2b", "P2a"))
             if c[0] in P and c[1] in P]
    rows = []
    for new, old in comps:
        print(f"\n== {new} 對 {old}")
        for j in range(6):
            dt = P[new]["T"][j] - P[old]["T"][j]
            txt = f"  J{j} dT {dt:+5.1f}"
            for it in items:
                x1, x2 = P[old][it][j], P[new][it][j]
                k = k_from_ratio(x1, P[old]["T"][j], x2, P[new]["T"][j]) if abs(dt) >= 2 else np.nan
                rows.append({"compare": f"{new}/{old}", "joint": j, "item": it, "dT": dt,
                             "change_pct": 100 * (x2 / x1 - 1), "k_pct_per_C": k})
                txt += f" | {it} {100 * (x2 / x1 - 1):+5.1f}%" + (f" (k {k:+.2f})" if np.isfinite(k) else "")
            print(txt)

    warm = {}
    for w in sorted(glob.glob(os.path.join(day_dir, "WARMUP", "six_warmup_full_*")), key=stamp):
        h = load_history(w)
        d = warm[stamp(w)] = {k: np.array([b[k] for b in h], float) for k in ("T", "B", "Tc")}
        print(f"\n== 暖機 {stamp(w)}（{len(h)} 批）擬合的 k [%/°C]")
        for j in range(6):
            s = f"  J{j} T {d['T'][0, j]:.1f}→{d['T'][-1, j]:.1f}"
            for it in ("Tc", "B"):
                k, se = k_from_warmup(d["T"][:, j], d[it][:, j])
                s += f"  {it} {k:+.2f}±{se:.2f}"
                rows.append({"compare": f"warmup_{stamp(w)}", "joint": j, "item": it,
                             "dT": d["T"][-1, j] - d["T"][0, j], "k_pct_per_C": k, "k_se": se})
                if j < 3:
                    s += f"（現用 {K_USED[it][j]:+.2f}）"
            print(s)

    out = os.path.join(day_dir, "analysis", f"cooling_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "cooling_result.csv"), index=False, encoding="utf-8-sig")
    plot(P, warm, os.path.join(out, "cooling_vs_temperature.png"))
    print("\n輸出：", out)


def plot(P, warm, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["Microsoft JhengHei"]
    plt.rcParams["axes.unicode_minus"] = False
    style = {"P0a": ("#2a6fbb", "o"), "P0b": ("#2a6fbb", "o"), "P1": ("#d9822b", "s"), "P1b": ("#d9822b", "D"),
             "P2a": ("#1b998b", "^"), "P2b": ("#1b998b", "v")}
    grey = ["#c4c4c4", "#8a8a8a", "#5e5e5e"]
    fig, ax = plt.subplots(2, 3, figsize=(12, 7), sharex="col")
    for r, (it, name) in enumerate((("Tc", "Tc [Nm]"), ("B", "B [Nm·s/rad]"))):
        for j in range(3):
            q = ax[r, j]
            for i, (w, d) in enumerate(warm.items()):
                q.plot(d["T"][:, j], d[it][:, j], ".", ms=5, color=grey[i % 3],
                       label=f"暖機 {w[-6:-4]}:{w[-4:-2]}")
            for lab in KNOWN:
                if lab in P:
                    c, m = style[lab]
                    q.plot(P[lab]["T"][j], P[lab][it][j], m, ms=9, color=c, mec="k", mew=0.6, label=lab)
            q.grid(alpha=0.3)
            if r == 0:
                q.set_title(f"J{j}")
            else:
                q.set_xlabel("關節溫度 [°C]")
            if j == 0:
                q.set_ylabel(name)
    hd, lb = ax[0, 0].get_legend_handles_labels()
    fig.legend(hd, lb, loc="upper center", ncol=len(lb), frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
