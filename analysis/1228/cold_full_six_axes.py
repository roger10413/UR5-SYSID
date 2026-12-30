"""
六軸總摩擦的冷熱比較：同一天「冷的 FULL」對「早上暖機完的 FULL #1」

tau_f = (正轉 − 反轉)/2，每個速度兩趟（先升速、後降速）分開算，不換算溫度。
差 = 冷 ÷ 熱 − 1；k = 差 ÷ 溫度差 [%/°C]（溫度取該 FULL 的關節溫度平均）。

用法：python analysis/1228/cold_full_six_axes.py <熱的資料夾> <冷的資料夾>
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
from constvel_fit import K_AXIS, SIX_POSE_DEG, SPEED_LEVELS, window_bounds  # noqa: E402


def load(p):
    d = pd.read_csv(max(glob.glob(os.path.join(p, "*.csv")), key=os.path.getsize))
    win, tf, T = window_bounds(SIX_POSE_DEG), np.full((6, len(SPEED_LEVELS), 2), np.nan), np.zeros(6)
    for j in range(6):
        q, tq = np.degrees(d[f"actual_q_{j}"].values), d[f"target_qd_{j}"].values
        tau = d[f"actual_current_{j}"].values * K_AXIS[j]
        T[j] = d[f"joint_temp_{j}"].mean()
        w = (q >= win[j][0]) & (q <= win[j][1])
        for i, v in enumerate(SPEED_LEVELS):
            m = []
            for s in (1, -1):
                k = np.where(w & (np.abs(tq - s * v) < 1e-4))[0]
                m.append([tau[r].mean() for r in np.split(k, np.where(np.diff(k) != 1)[0] + 1) if len(r) >= 10])
            if len(m[0]) != 2 or len(m[1]) != 2:
                raise SystemExit(f"J{j} {v} rad/s 段數 {len(m[0])}/{len(m[1])}，不是各 2 段")
            tf[j, i] = (np.array(m[0]) - np.array(m[1])) / 2
    return tf, T


hot, Th = load(sys.argv[1])
cold, Tc = load(sys.argv[2])
print("==", os.path.basename(sys.argv[2]), "對", os.path.basename(sys.argv[1]))
print("冷比熱高多少 %（下一列是兩趟各自的差）")
print("     溫度 熱→冷      " + "".join(f"{v:>8}" for v in SPEED_LEVELS))
for j in range(6):
    a = 100 * (cold[j].mean(1) / hot[j].mean(1) - 1)
    p = 100 * (cold[j] / hot[j] - 1)
    print(f"J{j}  {Th[j]:5.1f}→{Tc[j]:5.1f}      " + "".join(f"{x:+8.1f}" for x in a) + f"   k(0.20) {a[-1] / (Tc[j] - Th[j]):+.2f} %/°C")
    print(" " * 21 + "".join(f"{x:+.1f}/{y:+.1f}".rjust(8 if len(f'{x:+.1f}/{y:+.1f}') < 8 else 10) for x, y in p))
    print(" " * 6 + "熱的兩趟差 %   " + "".join(f"{x:+8.1f}" for x in 100 * (hot[j][:, 1] / hot[j][:, 0] - 1)))