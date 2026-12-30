"""
各軸的摩擦力矩占馬達力矩多少（六軸定速、取放）

六軸定速：每個速度取窗口內正轉、反轉的平均力矩（電流 × K_AXIS）
  tau_f = (正 − 反)/2、重力 H = (正 + 反)/2，占比 = tau_f / (tau_f + |H|)
  = 逆著重力轉時，馬達出的力矩裡有多少是用來克服摩擦。
取放：摩擦 = 電流力矩 − 剛體模型（重力＋慣性），只取關節在動的樣本；
  占比 = 平均|摩擦| / (平均|摩擦| + 平均|重力| + 平均|慣性|)。

用法：python analysis/1228/friction_share.py <資料夾或 csv> [...]（檔名含 pick 的當成取放）
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
from arm_model import gravity_torque, rigid_body_torque  # noqa: E402
from constvel_fit import K_AXIS, SPEED_LEVELS, window_bounds, SIX_POSE_DEG  # noqa: E402

PAYLOAD_KG = 1.30
V_MOVE = 0.01          # 取放：|target_qd| 大於這個才算在動 [rad/s]


def constvel(d):
    win = window_bounds(SIX_POSE_DEG)
    print(f"{'':4}{'重力H':>8}{'模型':>8} | 占比 % @" + "".join(f"{v:>7}" for v in SPEED_LEVELS) + " | tau_f@0.01  @0.05  @0.20")
    for j in range(6):
        q = np.degrees(d[f"actual_q_{j}"]); tq = d[f"target_qd_{j}"]; tau = d[f"actual_current_{j}"] * K_AXIS[j]
        w = (q >= win[j][0]) & (q <= win[j][1])
        f, h, tm = [], [], []
        for v in SPEED_LEVELS:
            m = []
            for s in (1, -1):
                k = np.where(w & (np.abs(tq - s * v) < 1e-4))[0]
                seg = [r for r in np.split(k, np.where(np.diff(k) != 1)[0] + 1) if len(r) >= 10]
                m.append(np.mean([tau.values[r].mean() for r in seg]))
                tm.append(np.mean([d[f"target_moment_{j}"].values[r].mean() for r in seg]))
            f.append((m[0] - m[1]) / 2); h.append((m[0] + m[1]) / 2)
        f, h = np.array(f), np.array(h)
        print(f"J{j}  {h.mean():8.2f}{np.mean(tm):8.2f} |          " + "".join(f"{x:7.0f}" for x in 100 * f / (f + np.abs(h)))
              + f" | {f[1]:8.2f}{f[4]:7.2f}{f[8]:7.2f}")


def pick(d):
    d = d.iloc[::5]
    Q, V, A = (d[[f"{n}_{j}" for j in range(6)]].values for n in ("actual_q", "target_qd", "target_qdd"))
    I = d[[f"actual_current_{j}" for j in range(6)]].values * np.array(K_AXIS)
    G = np.array([gravity_torque(q, PAYLOAD_KG) for q in Q])
    R = np.array([rigid_body_torque(q, v, a, PAYLOAD_KG) for q, v, a in zip(Q, V, A)])
    print(f"{'':4}{'動的樣本':>8}{'|摩擦|':>8}{'|重力|':>8}{'|慣性|':>8}{'占比%':>8}{'平均速度':>9}")
    for j in range(6):
        k = np.abs(V[:, j]) > V_MOVE
        f, g, i = (np.abs(x[k, j]).mean() for x in (I - R, G, R - G))
        print(f"J{j}  {k.sum():8d}{f:8.2f}{g:8.2f}{i:8.2f}{100 * f / (f + g + i):8.0f}{np.abs(V[k, j]).mean():9.3f}")


for p in sys.argv[1:]:
    p = p if p.endswith(".csv") else max(glob.glob(os.path.join(p, "*.csv")), key=os.path.getsize)
    print("==", os.path.basename(p))
    (pick if "pick" in os.path.basename(p) else constvel)(pd.read_csv(p))