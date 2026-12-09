"""報告圖 2 重畫：原始 B 與換算到 30 °C 的 B30（舊版兩個縱軸太亂）。

數字沿用 warmup_drift_1130.py（11/30 擬合 k，11/26 是獨立檢查）。產生兩個版本供選：
  A. B 對關節溫度：11/30 的點與擬合直線，11/26 的點看是否落在同一條線上。
  B. B 對時間：縱軸改成「相對 B30 平均的偏差 %」，所有子圖同一個縱軸，溫度寫在子圖角落，不另開縱軸。
12/9 決定報告先不放這張圖：11/30 只有約 3 °C 溫差，J1、J2 的變化和單點雜訊差不多大，畫出來看不清楚。
等冷卻測試（溫差較大、和時間分開）的資料進來，再用 A 版的畫法重畫。
用法：python warmup_fig2_redesign.py [輸出資料夾]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from warmup_drift_1130 import B, B26, K, SD, SD26, T26, T_MIN, T_REF, TEMP, comp  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams["font.sans-serif"] = ["Microsoft JhengHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["font.size"] = 13

GRAY, BLUE, ORANGE, INK = "#8a8a8a", "#2a6fdb", "#d9771e", "#333333"
T26_MIN = np.array([0, 65, 79, 92])          # 09:05、10:10、10:24、10:37
JOINTS = (0, 1, 2)


def b30_sd(sd, T, j):
    return np.asarray(sd) / (1 + K[j] * (np.asarray(T) - T_REF))


def wmean(y, s):
    w = 1 / np.asarray(s) ** 2
    return float(np.sum(w * np.asarray(y)) / np.sum(w))


def option_a(out):
    fig, ax = plt.subplots(1, 3, figsize=(15, 5))
    for a, j in zip(ax, JOINTS):
        m30 = wmean(comp(B[j], TEMP[j], j), b30_sd(SD[j], TEMP[j], j))
        tt = np.linspace(24.5, 32.2, 50)
        a.plot(tt, m30 * (1 + K[j] * (tt - T_REF)), "-", color=INK, lw=1.5, label="11/30 擬合直線", zorder=1)
        a.errorbar(TEMP[j], B[j], yerr=SD[j], fmt="o", color=BLUE, ms=7, capsize=3, label="11/30（用來擬合）", zorder=3)
        a.errorbar(T26[j], B26[j], yerr=SD26[j], fmt="s", color=ORANGE, mfc="white", mew=2, ms=8, capsize=3,
                   label="11/26（獨立檢查）", zorder=4)
        a.set_title(f"J{j}　k = -{abs(K[j]) * 100:.1f} %/°C")
        a.set_xlabel("關節溫度 [°C]")
        a.set_ylim(m30 * 0.85, m30 * 1.30)                 # 每格同樣是 B30 平均的 −15%～+30%，資料都在框內
        a.grid(alpha=0.25)
    ax[0].set_ylabel("B [N·m·s/rad]")
    ax[0].legend(fontsize=11, loc="upper right", frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig2_optA_B_vs_temp.png"), dpi=150)
    plt.close(fig)


def option_b(out):
    fig, ax = plt.subplots(2, 3, figsize=(15, 7.5), sharey=True)
    days = (("11/30", T_MIN, B, SD, TEMP), ("11/26", T26_MIN, B26, SD26, T26))
    for r, (day, tm, bb, ss, TT) in enumerate(days):
        for c, j in enumerate(JOINTS):
            a = ax[r, c]
            b30 = comp(bb[j], TT[j], j)
            m = wmean(b30, b30_sd(ss[j], TT[j], j))
            a.axhline(0, color=INK, lw=0.8)
            a.errorbar(tm, (np.asarray(bb[j]) / m - 1) * 100, yerr=np.asarray(ss[j]) / m * 100, fmt="o-",
                       color=GRAY, mfc="white", mew=1.5, ms=6, lw=1.2, capsize=3, label="原始 B")
            a.errorbar(tm, (b30 / m - 1) * 100, yerr=b30_sd(ss[j], TT[j], j) / m * 100, fmt="s-",
                       color=BLUE, ms=6, lw=2, capsize=3, label="換算到 30 °C（B30）")
            a.set_title(f"J{j}　{day}")
            a.text(0.97, 0.06, f"溫度 {TT[j][0]:.1f} → {TT[j][-1]:.1f} °C", transform=a.transAxes,
                   ha="right", fontsize=11, color=INK)
            a.grid(alpha=0.25)
            if r == 1:
                a.set_xlabel("分鐘")
        ax[r, 0].set_ylabel("相對 B30 平均 [%]")
    ax[0, 0].legend(fontsize=11, loc="upper right", frameon=False)
    ax[0, 0].set_ylim(-15, 25)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig2_optB_B_vs_time_pct.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else r"F:\cluade_code\ur5\analysis_1130"
    os.makedirs(out, exist_ok=True)
    option_a(out)
    option_b(out)
    print("圖已存：", out)
