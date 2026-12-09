"""重新規劃暖機用：11/30 連續一小時（13:37～14:33）的 B 對時間、溫度。

數字來自 report_figs_1209.py 的輸出（每軸只用 0.05 以上、取放也有的速度檔；暖機批、六軸 FULL、取放 FULL 都在內，
取放和六軸在同一時間一致，所以放在同一條時間線上）。
1. 指數擬合 B(t) = B∞ + A·exp(−t/τ)：τ、B∞、現在離 B∞ 還差多少、還要多久才到 1%。
2. B 對溫度的斜率（%/°C），和 11/26 比。
3. 漂移速度（%/分鐘）隨時間：不同停止門檻在什麼時候會成立。
"""
import sys
import numpy as np
from scipy.optimize import curve_fit

sys.stdout.reconfigure(encoding="utf-8")
# 時間 [分鐘，從 13:37 起]、B、sd_B、溫度（J0、J1、J2、J5）
T_MIN = np.array([0.0, 5.0, 8.0, 10.0, 12.0, 15.0, 22.0, 34.0, 45.0, 56.0])
KIND = ["warm"] * 6 + ["pick", "six", "pick", "six"]
B = {0: [29.33, 28.85, 28.61, 28.32, 28.14, 28.04, 27.55, 27.02, 26.63, 26.33],
     1: [20.58, 20.83, 18.67, 20.14, 19.27, 19.59, 19.47, 18.39, 17.78, 18.05],
     2: [28.29, 30.62, 28.35, 28.69, 29.12, 29.14, 26.67, 28.26, 26.66, 26.85],
     5: [3.47, 3.81, 3.83, 3.83, 3.93, 3.92, 3.83, 3.33, 3.16, 3.38]}
SD = {0: [0.41, 0.32, 0.34, 0.31, 0.31, 0.26, 0.29, 0.29, 0.33, 0.23],
      1: [1.94, 1.65, 1.43, 1.23, 1.41, 0.81, 0.43, 0.85, 0.33, 0.31],
      2: [1.65, 0.50, 1.04, 0.71, 0.35, 1.30, 0.74, 1.35, 0.60, 0.49],
      5: [0.16, 0.12, 0.12, 0.14, 0.13, 0.12, 0.16, 0.15, 0.27, 0.24]}
TEMP = {0: [27.0, 27.4, 27.6, 27.8, 28.0, 28.2, 28.7, 29.4, 29.7, 30.1],
        1: [27.6, 28.1, 28.3, 28.5, 28.7, 28.9, 29.5, 30.2, 30.6, 31.0],
        2: [28.6, 29.0, 29.2, 29.4, 29.6, 29.8, 30.3, 31.0, 31.4, 31.8],
        5: [32.1, 33.2, 33.7, 34.2, 34.7, 35.1, 36.3, 37.9, 38.9, 39.8]}


# 11/26 的四次六軸定速（09:05、10:10、10:24、10:37），只拿來獨立檢查溫度補償
B26 = {0: [30.504, 27.421, 25.912, 25.649], 1: [23.398, 19.079, 19.665, 19.500], 2: [32.264, 27.494, 27.211, 27.307]}
T26 = {0: [24.9, 28.9, 29.4, 29.8], 1: [25.4, 29.7, 30.2, 30.6], 2: [26.4, 30.1, 30.7, 31.2]}
SD26 = {0: [0.546, 0.481, 0.516, 0.517], 1: [0.596, 0.497, 0.459, 0.473], 2: [0.44, 0.229, 0.305, 0.252]}
T_REF = 30.0
K = {0: -0.033, 1: -0.043, 2: -0.041, 5: -0.016}     # 第 3 段 11/30 擬合的 B 溫度係數 [1/°C]


def expo(t, binf, a, tau):
    return binf + a * np.exp(-t / tau)


def comp(b, t, j):
    """換算到 T_REF：B30 = B / (1 + k·(T − T_REF))。"""
    return np.asarray(b) / (1 + K[j] * (np.asarray(t) - T_REF))


def rng(x):
    x = np.asarray(x)
    return (x.max() - x.min()) / x.mean() * 100


def slope(j, i, win, compensated):
    """到第 i 點為止、最近 win 分鐘的加權直線斜率 [%/min]；點不夠三個回傳 inf。"""
    m = (T_MIN <= T_MIN[i]) & (T_MIN >= T_MIN[i] - win)
    if m.sum() < 3:
        return np.inf
    y = comp(B[j], TEMP[j], j)[m] if compensated else np.array(B[j])[m]
    w = 1 / np.array(SD[j])[m] ** 2
    X = np.column_stack([np.ones(m.sum()), T_MIN[m]])
    c = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * y))
    return c[1] / y.mean() * 100


if __name__ == "__main__":
    print("== 1. 指數擬合 B(t) = B∞ + A·exp(−t/τ)（t 從 13:37 起，分鐘）")
    for j in (0, 1, 2, 5):
        y, s = np.array(B[j]), np.array(SD[j])
        try:
            p, cov = curve_fit(expo, T_MIN, y, p0=(y[-1] * 0.95, y[0] - y[-1] * 0.95, 30.0), sigma=s,
                               absolute_sigma=True, bounds=([0, -50, 2], [100, 50, 2000]), maxfev=20000)
            e = np.sqrt(np.diag(cov))
            res = (y - expo(T_MIN, *p)) / s
            now = expo(56.0, *p)
            t1 = p[2] * np.log(abs(p[1]) / (0.01 * p[0])) if abs(p[1]) > 0.01 * p[0] else 0.0   # |B − B∞| < 1%
            rate_now = -p[1] / p[2] * np.exp(-56.0 / p[2]) / now * 100
            print(f"   J{j}: B∞ {p[0]:.2f}±{e[0]:.2f}  A {p[1]:+.2f}  τ {p[2]:.0f}±{e[2]:.0f} min  χ²/dof {np.sum(res ** 2) / (len(y) - 3):.2f}"
                  f"  | 14:33 時離 B∞ 還差 {(now / p[0] - 1) * 100:+.1f}%，漂移 {rate_now:+.3f}%/min；到 1% 內約在第 {t1:.0f} 分鐘")
        except Exception as ex:                                  # noqa: BLE001
            print(f"   J{j}: 擬合失敗 {ex}")
    # 線性斜率（後半段）
    print("\n== 2. 線性漂移速度 [%/min]（加權直線擬合）")
    for j in (0, 1, 2, 5):
        y, s = np.array(B[j]), np.array(SD[j])
        for name, m in (("前 15 分鐘（暖機批）", T_MIN <= 15), ("15～56 分鐘", T_MIN >= 15), ("全部", T_MIN >= 0)):
            w = 1 / s[m] ** 2
            X = np.column_stack([np.ones(m.sum()), T_MIN[m]])
            c = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * y[m]))
            cov = np.linalg.inv(X.T @ (X * w[:, None]))
            print(f"   J{j} {name:12s} {c[1] / y[m].mean() * 100:+.3f} ± {np.sqrt(cov[1, 1]) / y[m].mean() * 100:.3f} %/min")
    print("\n== 3. B 對溫度 [%/°C]（加權直線擬合，全部點）")
    for j in (0, 1, 2, 5):
        y, s, tt = np.array(B[j]), np.array(SD[j]), np.array(TEMP[j])
        w = 1 / s ** 2
        X = np.column_stack([np.ones(len(y)), tt])
        c = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * y))
        cov = np.linalg.inv(X.T @ (X * w[:, None]))
        res = (y - X @ c) / s
        print(f"   J{j} {c[1] / y.mean() * 100:+.2f} ± {np.sqrt(cov[1, 1]) / y.mean() * 100:.2f} %/°C   χ²/dof {np.sum(res ** 2) / (len(y) - 2):.2f}"
              f"   溫度 {tt[0]:.1f} → {tt[-1]:.1f} °C（升 {(tt[-1] - tt[0]) / 56 * 60:.1f} °C/h）")

    # ---------- 4. 溫度補償：B30 = B / (1 + k·(T − 30)) ----------
    print(f"\n== 4. 換算到 {T_REF:.0f}°C 的 B（k 用第 3 段的 11/30 擬合值）")
    for j in (0, 1, 2, 5):
        raw, b30 = np.array(B[j]), comp(B[j], TEMP[j], j)
        print(f"   J{j} 11/30 原始 {raw.min():.2f}～{raw.max():.2f}（差 {(raw.max() / raw.min() - 1) * 100:.0f}%）"
              f" → 換算 {b30.min():.2f}～{b30.max():.2f}（差 {(b30.max() / b30.min() - 1) * 100:.1f}%）")
        if j in B26:                                   # 獨立檢查：k 沒有用 11/26 擬合
            r26, c26 = np.array(B26[j]), comp(B26[j], T26[j], j)
            print(f"       11/26 原始 {r26.min():.2f}～{r26.max():.2f}（差 {(r26.max() / r26.min() - 1) * 100:.0f}%）"
                  f" → 換算 {c26.min():.2f}～{c26.max():.2f}（差 {(c26.max() / c26.min() - 1) * 100:.1f}%）"
                  f"；兩天換算後平均差 {(c26.mean() / b30.mean() - 1) * 100:+.1f}%")

    # ---------- 5. 重播停止條件 ----------
    print("\n== 5. 用 11/30 的序列重播：每一批結束時，各條件會不會說「可以停」")
    rules = {
        "現行：原始 B 最近 3 批差 < 3%（J0～J2）": lambda i: all(rng(B[j][i - 2:i + 1]) < 3 for j in (0, 1, 2)),
        "斜率：原始 B 最近 15 分鐘 |斜率| < 0.05%/min（J0～J2）": lambda i: all(abs(slope(j, i, 15, False)) < 0.05 for j in (0, 1, 2)),
        "新：換算 B30 最近 3 批差 < 3%（J0），J1/J2 < max(5%, 2·sd)": lambda i: (
            rng(comp(B[0], TEMP[0], 0)[i - 2:i + 1]) < 3
            and all(rng(comp(B[j], TEMP[j], j)[i - 2:i + 1]) < max(5, 200 * np.median(SD[j][i - 2:i + 1]) / np.mean(B[j][i - 2:i + 1]))
                    for j in (1, 2))),
        "新：換算 B30 最近 15 分鐘 |斜率| < 0.05%/min（J0）": lambda i: abs(slope(0, i, 15, True)) < 0.05,
    }
    for name, f in rules.items():
        ok = [T_MIN[i] for i in range(2, len(T_MIN)) if T_MIN[i] >= 6 and f(i)]
        print(f"   {name}\n       成立的批（分鐘）：{', '.join(f'{t:.0f}' for t in ok) if ok else '56 分鐘內都不成立'}")

    # ---------- 圖：原始 B vs 換算到 30°C，11/30 和 11/26 ----------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["Microsoft JhengHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    t26 = np.array([9 * 60 + 5, 10 * 60 + 10, 10 * 60 + 24, 10 * 60 + 37]) - (9 * 60 + 5)
    fig, ax = plt.subplots(2, 3, figsize=(14, 7.5))
    for c, j in enumerate((0, 1, 2)):
        for r, (tt, b, T, sd, day) in enumerate(((T_MIN, B[j], TEMP[j], SD[j], "11/30（13:37 起）"),
                                                 (t26, B26[j], T26[j], SD26[j], "11/26（09:05 起）"))):
            a = ax[r, c]
            a.errorbar(tt, b, yerr=sd, fmt="o-", color="#9e9e9e", capsize=3, label="原始 B")
            a.errorbar(tt, comp(b, T, j), yerr=np.asarray(sd) / (1 + K[j] * (np.asarray(T) - T_REF)), fmt="s-",
                       color="#1f77b4", capsize=3, label=f"換算到 {T_REF:.0f}°C")
            m = np.mean(comp(b, T, j))
            a.set_ylim(m * 0.8, m * 1.25)                    # 每格同樣是平均的 −20%～+25%，比較變化大小
            a.set_title(f"J{j}  {day}"); a.set_xlabel("分鐘"); a.grid(alpha=0.3)
            a2 = a.twinx(); a2.plot(tt, T, "^:", color="#d62728", ms=4); a2.set_ylabel("溫度 [°C]", color="#d62728")
            a2.tick_params(axis="y", colors="#d62728")
        ax[0, c].legend(fontsize=9, loc="upper right")
    ax[0, 0].set_ylabel("B [N·m·s/rad]"); ax[1, 0].set_ylabel("B [N·m·s/rad]")
    fig.tight_layout()
    out = r"F:\cluade_code\ur5\analysis_1130\warmup_B_compensated.png"
    fig.savefig(out, dpi=130); plt.close(fig)
    print("圖已存：", out)
