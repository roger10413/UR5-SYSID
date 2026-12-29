# -*- coding: utf-8 -*-
"""冷卻測試講解圖：停著不動（溫度幾乎不變）對 關電變冷，B 與 Tc 的變化 [%]。只讀資料。
兩天的關電時間不同（119、96 分），所以每天各畫一根柱子，不取平均。
資料：12/24、12/28 的 cooling_result.csv（analysis/cooling/cooling_analysis.py 產生，自動抓最新一份）。
灰帶：短量測馬上重複一次（P0b 對 P0a、P1b 對 P1）J0～J2 的最大差。
用法：python analysis/1228/cooling_two_steps_fig.py [--root F:/cluade_code/ur5]
"""
import argparse
import glob
import os
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({"font.family": ["Microsoft JhengHei"], "axes.unicode_minus": False, "font.size": 14})
DAYS = ("1224", "1228")
OFF_MIN = {"1224": ("12/24", 119), "1228": ("12/28", 96)}      # 關電停多久 [分]
STEPS = (("P1/P0", "① 通電，停著不動 91 分\n溫度幾乎不變"), ("P2a/P1", "② 關電，停著變冷\n溫度降約 5 °C"))
ITEMS = (("B", "B（黏滯摩擦）變化 [%]", ("#f0b594", "#d9622b")), ("Tc", "Tc（庫倫摩擦）變化 [%]", ("#9dbfe6", "#2a6fbb")))
W = 0.38


def load(root):
    d = {}
    for day in DAYS:
        f = sorted(glob.glob(os.path.join(root, f"data_{day}", "analysis", "cooling_*", "cooling_result.csv")),
                   key=lambda p: os.path.basename(os.path.dirname(p)))[-1]
        t = pd.read_csv(f)
        t["joint"] = pd.to_numeric(t["joint"], errors="coerce")
        d[day] = t
        print(day, f)
    return d


def val(t, cmp_, j, it):
    r = t[(t["compare"] == cmp_) & (t["joint"] == j) & (t["item"] == it)]
    return float(r["change_pct"].iloc[0]) if len(r) else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="F:/cluade_code/ur5")
    a = ap.parse_args()
    d = load(a.root)
    fig, ax = plt.subplots(2, 2, figsize=(13, 9), sharex=True, sharey=True)
    for r, (it, ylab, cols) in enumerate(ITEMS):
        rep = [val(d[day], c, j, it) for day in DAYS for c in ("P0b/P0a", "P1b/P1") for j in range(3)]
        band = max(abs(v) for v in rep if v is not None)
        print(it, "band ±%.2f" % band)
        for k, (cmp_, title) in enumerate(STEPS):
            q = ax[r, k]
            q.axhspan(-band, band, color="#dcdcdc", lw=0, zorder=0)
            for j in range(3):
                for i, day in enumerate(DAYS):
                    v = val(d[day], cmp_, j, it)
                    x = j + (i - 0.5) * W
                    q.bar(x, v, width=W * 0.94, color=cols[i], zorder=2, label=None if j else
                          OFF_MIN[day][0] + (f"（關電 {OFF_MIN[day][1]} 分）" if k else "（通電 91 分）"))
                    q.text(x, v + (0.5 if v >= 0 else -0.5), f"{v:+.1f}", ha="center",
                           va="bottom" if v >= 0 else "top", fontsize=13, fontweight="bold", zorder=4)
                    print(it, cmp_, day, f"J{j}", round(v, 2))
            q.axhline(0, color="k", lw=0.9, zorder=3)
            q.set_xticks(range(3), ["J0", "J1", "J2"])
            q.set_ylim(-7, 33)
            q.grid(axis="y", alpha=0.3)
            q.legend(loc="upper left", frameon=False, fontsize=13)
            if r == 0:
                q.set_title(title, fontsize=17)
            if k == 0:
                q.set_ylabel(ylab)
    fig.legend([plt.Rectangle((0, 0), 1, 1, color="#dcdcdc")], ["灰帶＝馬上再量一次也會差的範圍"],
               loc="upper center", frameon=False, fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out = os.path.join(a.root, "data_1228", "analysis", "report_fig_cooling_" + datetime.now().strftime("%Y%m%d_%H%M%S"))
    os.makedirs(out)
    p = os.path.join(out, "w1230_fig1_cooling_two_steps.png")
    fig.savefig(p, dpi=150)
    print(p)


if __name__ == "__main__":
    main()