# -*- coding: utf-8 -*-
"""
12/30 報告的圖與數字（資料：12/24 上機）。只讀資料，不連手臂。

圖 1：冷卻測試，Tc、B 對關節溫度（J0～J2），灰點是當天兩次暖機
圖 2：暖機每一批的 Tc（J1、J2），看兩個水準之間的跳動
圖 3：冷的六軸 FULL 對 FULL #1，各速度的總摩擦 τ_f 差多少（J0～J2）
健康指標趨勢圖（圖 4）由 health_index.py --baseline-until 20261217 產生，這裡只複製過來改檔名。

用法：python analysis/1224/report_figs_1230.py [--root F:/cluade_code/ur5]
輸出：<root>/data_1224/analysis/report_figs_1230_<時間戳>/
"""
import argparse
import glob
import json
import os
import shutil
import sys
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SPEEDS = [0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.16, 0.2]
LABELS = ["P0a", "P0b", "P1", "P2a", "P2b"]
STYLE = {"P0a": ("#2a6fbb", "o", "熱、剛動過（P0a、P0b）"), "P0b": ("#2a6fbb", "o", None),
         "P1": ("#d9822b", "s", "通電停 91 分後（P1）"),
         "P2a": ("#1b998b", "^", "關電停 119 分後（P2a）"), "P2b": ("#1b998b", "v", "P2a 之後再一次（P2b）")}


def history(folder):
    with open(os.path.join(folder, "warmup_history.json"), encoding="utf-8") as f:
        h = json.load(f)["history"]
    return {k: np.array([b[k] for b in h], float) for k in ("T", "B", "Tc", "t_min")}


def runs(day, kind):
    return sorted(glob.glob(os.path.join(day, "WARMUP", f"six_warmup_{kind}_*")), key=lambda p: p[-15:])


def fig1(quick, full, out):
    fig, ax = plt.subplots(2, 3, figsize=(13, 7.6), sharex="col")
    for r, (it, name) in enumerate((("Tc", "Tc [N·m]"), ("B", "B [N·m·s/rad]"))):
        for j in range(3):
            q = ax[r, j]
            for d, c, lab in zip(full, ("#c0c0c0", "#6f6f6f"), ("上午暖機（冷機開始）", "下午暖機")):
                q.plot(d["T"][:, j], d[it][:, j], ".", ms=6, color=c, label=lab)
            for lab, d in zip(LABELS, quick):
                c, m, txt = STYLE[lab]
                q.plot(d["T"][0, j], d[it][0, j], m, ms=10, color=c, mec="k", mew=0.7, label=txt)
            q.grid(alpha=0.3)
            if r == 0:
                q.set_title(f"J{j}", fontsize=14)
            else:
                q.set_xlabel("關節溫度 [°C]")
        ax[r, 0].set_ylabel(name)
    hd, lb = ax[0, 0].get_legend_handles_labels()
    fig.legend(hd, lb, loc="upper center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(os.path.join(out, "w1230_fig1_cooling_vs_temperature.png"), dpi=170)
    plt.close(fig)


def fig2(full, out):
    fig, ax = plt.subplots(2, 2, figsize=(13, 7), sharex="col", sharey="row")
    for c, (d, name) in enumerate(zip(full, ("上午暖機（冷機開始）", "下午暖機"))):
        for r, j in enumerate((1, 2)):
            q = ax[r, c]
            q.plot(d["t_min"], d["Tc"][:, j], "o-", ms=5, lw=1, color="#2a6fbb")
            q.grid(alpha=0.3)
            for i in range(0, len(d["t_min"]), 6):
                q.annotate(f"{d['T'][i, j]:.1f}°C", (d["t_min"][i], d["Tc"][i, j]), xytext=(0, 9),
                           textcoords="offset points", ha="center", fontsize=9, color="#555555", zorder=5,
                           bbox={"fc": "white", "ec": "none", "alpha": 0.85, "pad": 1})
            if r == 0:
                q.set_title(name, fontsize=13)
            else:
                q.set_xlabel("暖機開始後 [分]")
            if c == 0:
                q.set_ylabel(f"J{j} Tc [N·m]")
            q.margins(y=0.15)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "w1230_fig2_tc_two_levels.png"), dpi=170)
    plt.close(fig)


def fig3(rec, out):
    a, b = (rec[rec.time == t].set_index("joint") for t in ("09:33:20", "13:49:36"))
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.6), sharey=True)
    for j in range(3):
        x1 = np.array([a.loc[j, f"tauf_{v}"] for v in SPEEDS])
        x2 = np.array([b.loc[j, f"tauf_{v}"] for v in SPEEDS])
        s1 = np.array([a.loc[j, f"se_tauf_{v}"] for v in SPEEDS])
        s2 = np.array([b.loc[j, f"se_tauf_{v}"] for v in SPEEDS])
        y = 100 * (x2 / x1 - 1)
        e = 100 * x2 / x1 * np.hypot(s1 / x1, s2 / x2)
        q = ax[j]
        q.axhline(0, color="k", lw=0.8)
        q.errorbar(SPEEDS, y, e, fmt="o-", ms=6, lw=1.2, capsize=3, color="#1b998b")
        q.set_xscale("log")
        q.set_xticks([0.005, 0.01, 0.02, 0.05, 0.1, 0.2], ["0.005", "0.01", "0.02", "0.05", "0.1", "0.2"])
        q.minorticks_off()
        q.set_title(f"J{j}（低 {a.loc[j, 'T_fit'] - b.loc[j, 'T_fit']:.1f} °C）", fontsize=13)
        q.set_xlabel("速度 [rad/s]")
        q.grid(alpha=0.3)
        print(f"圖 3 J{j} " + "  ".join(f"{v}: {p:+.1f}±{u:.1f}%" for v, p, u in zip(SPEEDS, y, e)))
    ax[0].set_ylabel("總摩擦 τ_f：冷的比熱的高多少 [%]")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "w1230_fig3_cold_full_by_speed.png"), dpi=170)
    plt.close(fig)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=r"F:\cluade_code\ur5")
    a = ap.parse_args()
    plt.rcParams.update({"font.sans-serif": ["Microsoft JhengHei"], "axes.unicode_minus": False, "font.size": 12})
    day = os.path.join(a.root, "data_1224")
    quick, full = [history(p) for p in runs(day, "quick")], [history(p) for p in runs(day, "full")]
    if len(quick) != 5 or len(full) != 2:
        raise SystemExit(f"短量測 {len(quick)} 次、暖機 {len(full)} 次，應該是 5 次和 2 次")
    out = os.path.join(day, "analysis", f"report_figs_1230_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out)
    fig1(quick, full, out)
    fig2(full, out)

    # 健康指標：找最新一次「前四天當基準」、而且含 12/24 三次的輸出
    for h in sorted(glob.glob(os.path.join(a.root, "health", "health_*")), reverse=True):
        base = pd.read_csv(os.path.join(h, "health_baseline.csv"))
        rec = pd.read_csv(os.path.join(h, "health_record.csv"))
        rec = rec[rec.day == "2026-12-24"]
        if rec.time.nunique() == 3 and "20261217" in base.to_csv().replace("-", ""):
            break
    else:
        raise SystemExit("找不到 --baseline-until 20261217 的健康指標輸出，先跑 health_index.py")
    print("健康指標：", os.path.basename(h))
    fig3(rec, out)
    shutil.copy(glob.glob(os.path.join(h, "hi_trend_ur52022_*.png"))[0],
                os.path.join(out, "w1230_fig4_health_trend_day5.png"))

    m, n = full
    print(f"J1 上午 Tc 第 4～17 批 {m['Tc'][3:17, 1].mean():.3f}、第 18 批以後 {m['Tc'][17:, 1].mean():.3f}")
    print(f"J2 上午 Tc 第 1～10 批 {m['Tc'][:10, 2].mean():.3f}（{m['T'][0, 2]:.1f}～{m['T'][9, 2]:.1f} °C）、"
          f"第 11 批以後 {m['Tc'][10:, 2].mean():.3f}；第 10 批 {m['t_min'][9]:.0f} 分")
    print(f"J2 下午 Tc 第 6～17 批 {n['Tc'][5:17, 2].mean():.3f}（{n['T'][5, 2]:.1f}～{n['T'][16, 2]:.1f} °C）、"
          f"第 18～23 批 {n['Tc'][17:23, 2].mean():.3f}（{n['T'][17, 2]:.1f}～{n['T'][22, 2]:.1f} °C，"
          f"{n['t_min'][17]:.0f}～{n['t_min'][22]:.0f} 分）、最後一批 {n['Tc'][-1, 2]:.3f}")
    print("輸出：", out)


if __name__ == "__main__":
    main()
