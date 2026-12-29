# -*- coding: utf-8 -*-
"""冷卻測試講解圖：停著不動（溫度不變）對 關電變冷，B 與 Tc 的變化 [%]，兩天疊在一起。只讀資料。
資料：12/24、12/28 的 cooling_result.csv（analysis/cooling/cooling_analysis.py 產生，自動抓最新一份）。
灰帶：短量測馬上重複一次（P0b 對 P0a、P1b 對 P1）J0～J2 的最大差。
用法：python analysis/1228/cooling_two_steps_fig.py [--root F:/cluade_code/ur5]
"""
import argparse, glob, os
from datetime import datetime
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({"font.family": ["Microsoft JhengHei"], "axes.unicode_minus": False, "font.size": 14})
DAYS = ("1224", "1228")
MARK = {"1224": ("o", "12/24"), "1228": ("D", "12/28")}
STEPS = (("P1/P0", "① 通電，停著不動 90 分\n溫度幾乎不變"), ("P2a/P1", "② 關電，停 96～119 分\n溫度降約 5 °C"))
ITEMS = (("B", "B（黏滯摩擦）變化 [%]", "#d9622b"), ("Tc", "Tc（庫倫摩擦）變化 [%]", "#2a6fbb"))

ap = argparse.ArgumentParser(); ap.add_argument("--root", default="F:/cluade_code/ur5"); a = ap.parse_args()
d = {}
for day in DAYS:
    f = sorted(glob.glob(os.path.join(a.root, f"data_{day}", "analysis", "cooling_*", "cooling_result.csv")),
               key=lambda p: os.path.basename(os.path.dirname(p)))[-1]
    t = pd.read_csv(f); t["joint"] = pd.to_numeric(t["joint"], errors="coerce")
    d[day] = t; print(day, f)

def val(day, cmp_, j, it):
    t = d[day]; r = t[(t["compare"] == cmp_) & (t["joint"] == j) & (t["item"] == it)]
    return float(r["change_pct"].iloc[0]) if len(r) else None

fig, ax = plt.subplots(2, 2, figsize=(12, 8.6), sharex=True, sharey=True)
for r, (it, ylab, col) in enumerate(ITEMS):
    rep = [abs(v) for day in DAYS for c in ("P0b/P0a", "P1b/P1") for j in range(3)
           if (v := val(day, c, j, it)) is not None]
    band = max(rep); print(it, "repeat band ±%.2f" % band, len(rep))
    for k, (cmp_, title) in enumerate(STEPS):
        q = ax[r, k]
        q.axhspan(-band, band, color="#d0d0d0", alpha=0.7, lw=0, zorder=0)
        q.axhline(0, color="k", lw=0.9, zorder=1)
        for j in range(3):
            v = [val(day, cmp_, j, it) for day in DAYS]; m = sum(v) / 2
            print(it, cmp_, f"J{j}", [round(x, 2) for x in v], "mean %.2f" % m)
            q.bar(j, m, width=0.55, color=col, alpha=0.55, zorder=2)
            for day, x in zip(DAYS, v):
                q.plot(j, x, MARK[day][0], ms=8, mfc="white", mec="k", mew=1.4, zorder=4)
            q.text(j, max(v + [band]) + 1.0, f"{m:+.0f}%" if abs(m) >= 0.5 else "0%", ha="center", va="bottom", fontsize=17, fontweight="bold", color=col)
        q.set_xticks(range(3), ["J0", "J1", "J2"]); q.set_ylim(-6, 28); q.grid(axis="y", alpha=0.3)
        if r == 0: q.set_title(title, fontsize=17)
        if k == 0: q.set_ylabel(ylab)
h = [plt.Rectangle((0, 0), 1, 1, color="#808080", alpha=0.55), plt.Rectangle((0, 0), 1, 1, color="#d0d0d0")] + \
    [plt.Line2D([], [], ls="", marker=MARK[x][0], ms=8, mfc="white", mec="k", mew=1.4) for x in DAYS]
fig.legend(h, ["長條＝兩次平均", "灰帶＝馬上再量一次也會差的範圍", "12/24", "12/28"], loc="upper center", ncol=4, frameon=False, fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.95))
out = os.path.join(a.root, "data_1228", "analysis", "report_fig_cooling_" + datetime.now().strftime("%Y%m%d_%H%M%S"))
os.makedirs(out); p = os.path.join(out, "w1230_fig1_cooling_two_steps.png"); fig.savefig(p, dpi=150); print(p)