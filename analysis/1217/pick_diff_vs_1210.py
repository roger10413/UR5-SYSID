"""
取放 vs 六軸定速：同一個速度的摩擦力矩差，12/10 下午兩次和 12/17 一次疊在同一張圖。

目的：單看一次分不出偏差是固定的還是雜訊。三次落在同一個位置的是固定偏差（姿態、負載不同造成，
可以事先校正）；三次跳來跳去的是雜訊（那一軸用取放比較不可靠）。

方法和 analysis/1210/pick_place_1210.py 的 compare_pick_six 完全相同（直接呼叫它，只關掉它自己的畫圖）：
每次取放用前後兩次六軸定速對時間內插到取放的時間中點，六軸再在 log 速度上內插到取放的速度檔。
只放前後都有六軸的取放（12/10 午休前那次沒被夾住，不放）。
會 import robot/ 的 ur5_pick_place_ident、ur5_six_axis_ident 拿站點與規劃（只 import，不執行 main）。

輸出：data_1217/analysis/pick_diff_vs_1210_<時間戳>/pick_tauf_diff_1210_1217.png、pick_tauf_diff_points.csv
用法：python analysis/1217/pick_diff_vs_1210.py
"""
import csv
import os
import sys
from datetime import datetime

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "1210"))
import pick_place_1210 as m  # noqa: E402

DAYS = [("12/10", r"F:\cluade_code\ur5\data_1210"), ("12/17", r"F:\cluade_code\ur5\data_1217")]
OUT_ROOT = r"F:\cluade_code\ur5\data_1217\analysis"
# 每一次取放的樣式：12/10 兩次用藍色系，12/17 用橘色（同一個 x，不左右錯開）
STYLE = {"12/10": [("#2f6db5", "o"), ("#7fa9dc", "^")], "12/17": [("#e8711a", "s")]}


def day_table(day_dir):
    """跑 compare_pick_six（不畫圖），回傳 {j: [有夾住的取放 row…]}。"""
    m.D = day_dir
    m.plot_pick_six = lambda table, out: None
    m.plot_tauf_diff = lambda table, out: None
    moves, poses = m.pp.plan_pick_place(m.pp.stage_speeds("FULL"))
    picks = []
    for p in [p for p in m.csvs("PICK", "pick_place_p130_*") if m.STAGE_OF(p) == "FULL"]:
        df, _ = m.trim_approach(m.ppf.load_csv(p), poses)
        picks.append((m.hhmm(p), m.ppf.analyze_transfer(df, m.W), df, p))
    before = set(os.listdir(os.path.join(day_dir, "analysis")))
    table = m.compare_pick_six(picks)
    for d in set(os.listdir(os.path.join(day_dir, "analysis"))) - before:   # compare_pick_six 建的空資料夾
        full = os.path.join(day_dir, "analysis", d)
        if os.path.isdir(full) and not os.listdir(full):
            os.rmdir(full)
    return {j: [x for x in table[j]["pick"] if x["bracketed"]] for j in range(6)}


def plot(runs, out):
    from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator
    plt = m.hx._setup_mpl()
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5), sharex=True)
    lim = 6.0
    for j in range(6):
        ax = axes.flat[j]
        for label, x, (color, marker) in runs[j]:
            spd = [pt[0] for pt in x["pts"]]
            ax.plot(spd, x["d_lv"], color=color, lw=1.8, marker=marker, ms=7, label=label)
            if len(x["d_lv"]):
                lim = max(lim, float(np.ceil(np.nanmax(np.abs(x["d_lv"])))) + 1.0)
        ax.axhline(0, color=m.hx.COL["ink2"], lw=1)
        ax.axhspan(-2, 2, color=m.hx.COL["band"], zorder=0)
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(FixedLocator([0.01, 0.02, 0.05, 0.1, 0.2]))
        ax.xaxis.set_major_formatter(FixedFormatter(["0.01", "0.02", "0.05", "0.1", "0.2"]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_title(f"J{j}", loc="left")
        m._axes_style(ax)
        if j % 3 == 0:
            ax.set_ylabel("取放比六軸高 [%]")
        if j >= 3:
            ax.set_xlabel("速度 [rad/s]（對數）")
    for ax in axes.flat:
        ax.set_ylim(-lim, lim)
    axes.flat[0].legend(loc="lower right", frameon=False, fontsize=10)
    fig.suptitle("同一個速度的摩擦力矩：取放 vs 六軸定速，12/10 兩次與 12/17（灰帶 ±2%）")
    fig.tight_layout()
    png = os.path.join(out, "pick_tauf_diff_1210_1217.png")
    fig.savefig(png, dpi=150)
    plt.close(fig)
    print(f"圖：{png}")


def main():
    runs = {j: [] for j in range(6)}
    for day, d in DAYS:
        tab = day_table(d)
        for j in range(6):
            for k, x in enumerate(tab[j]):
                hm = f"{x['tag'][:2]}:{x['tag'][2:]}"
                runs[j].append((f"{day} {hm}", x, STYLE[day][k % len(STYLE[day])]))
    out = os.path.join(OUT_ROOT, f"pick_diff_vs_1210_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "pick_tauf_diff_points.csv"), "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["joint", "run", "speed_rad_s", "diff_pct", "dTc_pct"])
        for j in range(6):
            for label, x, _ in runs[j]:
                for (v, *_), dv in zip(x["pts"], x["d_lv"]):
                    w.writerow([j, label, f"{v:.4f}", f"{dv:+.2f}", f"{x['dTc']:+.2f}"])
    print("\n== 三次比較（每個速度：各次的差 %，以及三次的全距）")
    for j in range(6):
        speeds = sorted({round(pt[0], 4) for _, x, _ in runs[j] for pt in x["pts"]})
        print(f"J{j}  Tc 差：" + "、".join(f"{lab} {x['dTc']:+.1f}%" for lab, x, _ in runs[j]))
        for v in speeds:
            vals = [float(dv) for _, x, _ in runs[j] for (s, *_), dv in zip(x["pts"], x["d_lv"]) if round(s, 4) == v]
            print(f"   {v:.4f}: " + " ".join(f"{a:+5.1f}" for a in vals) + f"   全距 {max(vals) - min(vals):.1f}")
    plot(runs, out)


if __name__ == "__main__":
    main()
