"""
UR5（CB3）官方 DH 運動學與名目剛體模型（離線分析用）
================================================================

fk_frames 與 ur5_j3_const_velocity_ident.fk_frames 相同（上機程式的安全檢查仍用自己的那一份）；
連桿質量、重心、gravity_torque 原在 ur5_six_axis_ident.py，rigid_body_torque 原在 ur5_pick_place_ident.py。

★ 這個資料夾（analysis/lib/）只放離線分析：不連線、不送指令。上機程式（robot/）只在跑的當下需要時 import：
  - ur5_six_axis_warmup.py：每批的定速回歸（constvel_fit.analyze_constvel）、B30 換算（warmup_fit.compensate）、
    暖機完成判定（warmup_fit.temperature_settled、temp_rates）與 B30 變化紀錄（warmup_fit.b30_spread）
  - ur5_pick_place_ident.py：跑完的動作檢查（pick_place_fit.trim_approach、run_check）
  改這幾個函式會改到上機時的判斷：要跑 tests/，3080 也要 git pull。其他函式只有分析端用。
  本資料夾不得 import robot/ 的程式；和上機程式重複的常數由 tests/test_analysis_lib.py 逐一比對。
"""

import math

import numpy as np


DH_D = (0.089159, 0.0, 0.0, 0.10915, 0.09465, 0.0823)
DH_A = (0.0, -0.425, -0.39225, 0.0, 0.0, 0.0)
DH_ALPHA = (math.pi / 2, 0.0, 0.0, math.pi / 2, -math.pi / 2, 0.0)


def fk_frames(q):
    """UR5 官方 DH 的各座標系（4×4），frames[k] 為第 k 軸之後的座標系；frames[6] 為法蘭。"""
    T = np.eye(4)
    frames = [T.copy()]
    for th, d, a, al in zip(q, DH_D, DH_A, DH_ALPHA):
        ct, st, ca, sa = math.cos(th), math.sin(th), math.cos(al), math.sin(al)
        T = T @ np.array([[ct, -st * ca, st * sa, a * ct],
                          [st, ct * ca, -ct * sa, a * st],
                          [0.0, sa, ca, d],
                          [0.0, 0.0, 0.0, 1.0]])
        frames.append(T.copy())
    return frames


def flange_pos(q_deg):
    """法蘭位置 [m]（底座座標）；q_deg 為六軸角度 [deg]。"""
    return fk_frames([math.radians(x) for x in q_deg])[6][:3, 3].copy()


LINK_M = (3.7, 8.393, 2.33, 1.219, 1.219, 0.1879)        # UR 官方 DH 頁面（UR5，CB3）連桿質量 [kg]
LINK_COM = ((0, -0.02561, 0.00193), (0.2125, 0, 0.11336), (0.15, 0, 0.0265),
            (0, -0.0018, 0.01634), (0, 0.0018, 0.01634), (0, 0, -0.001159))   # 重心（各連桿 DH 座標系）[m]
TOOL_COG = (0.001, 0.001, 0.074)                           # 末端工具重心（法蘭座標，教導器設定）[m]


def gravity_torque(q, payload_kg, g=9.81):
    """撐住重力的六軸力矩 [N·m]（名目模型：官方連桿點質量 + 負載點質量；正負號同 target_moment）。"""
    fr = fk_frames(q)
    pts = [(LINK_M[i], fr[i + 1][:3, :3] @ np.array(LINK_COM[i]) + fr[i + 1][:3, 3], i) for i in range(6)]
    pts.append((payload_kg, fr[6][:3, :3] @ np.array(TOOL_COG) + fr[6][:3, 3], 5))
    up = np.array([0.0, 0.0, g])
    return np.array([sum(float(np.cross(c - fr[j][:3, 3], m * up) @ fr[j][:3, 2]) for m, c, i in pts if i >= j)
                     for j in range(6)])


def rigid_body_torque(q, qd, qdd, payload_kg, gravity=True, g=9.81):
    """名目剛體逆動力學（Newton–Euler；官方連桿質量、重心當點質量 + 負載點質量；不含轉子、摩擦）[N·m]。"""
    fr = fk_frames(q)
    z = [f[:3, 2] for f in fr]; p = [f[:3, 3] for f in fr]
    w, dw = np.zeros(3), np.zeros(3)
    a = np.array([0.0, 0.0, g if gravity else 0.0])
    Fl, Ml = [], []
    for i in range(6):
        w_new = w + z[i] * qd[i]
        dw = dw + z[i] * qdd[i] + np.cross(w, z[i] * qd[i])
        w = w_new
        R = fr[i + 1][:3, :3]
        bodies = [(LINK_M[i], np.array(LINK_COM[i]))] + ([(payload_kg, np.array(TOOL_COG))] if i == 5 else [])
        F, M = np.zeros(3), np.zeros(3)
        for m, com in bodies:
            r = R @ com + p[i + 1] - p[i]
            f = m * (a + np.cross(dw, r) + np.cross(w, np.cross(w, r)))
            F += f; M += np.cross(r, f)
        Fl.append(F); Ml.append(M)
        dd = p[i + 1] - p[i]
        a = a + np.cross(dw, dd) + np.cross(w, np.cross(w, dd))
    tau, f, n = np.zeros(6), np.zeros(3), np.zeros(3)
    for i in range(5, -1, -1):
        n = Ml[i] + n + np.cross(p[i + 1] - p[i], f)
        f = Fl[i] + f
        tau[i] = n @ z[i]
    return tau
