"""
定速摩擦回歸（六軸定速、暖機每批、健康指標共用）
================================================================

每軸在窗口（整數個馬達圈）內、target_qd = ±v 的段落，正反轉分開回歸 tau = B·qd + C·方向，再合併
  B = (B₊ + B₋)/2、Tc = (C₊ + C₋)/2、H̄ = (C₊ − C₋)/2。
analyze_angle_window、combine_directions 原在 ur5_j3_const_velocity_ident.py（以 joint_index 參數化）；
window_bounds、analyze_constvel、summary_lines 原在 ur5_six_axis_ident.py。算式一字未改。

★ 這個資料夾（analysis/lib/）只放離線分析：不連線、不送指令。上機程式（robot/）只在跑的當下需要時 import：
  - ur5_six_axis_warmup.py：每批的定速回歸（constvel_fit.analyze_constvel）、B30 換算（warmup_fit.compensate）、
    暖機完成判定（warmup_fit.temperature_settled、temp_rates）與 B30 變化紀錄（warmup_fit.b30_spread）
  - ur5_pick_place_ident.py：跑完的動作檢查（pick_place_fit.trim_approach、run_check）
  改這幾個函式會改到上機時的判斷：要跑 tests/，3080 也要 git pull。其他函式只有分析端用。
  本資料夾不得 import robot/ 的程式；和上機程式重複的常數由 tests/test_analysis_lib.py 逐一比對。
"""

import csv
import math

import numpy as np


# 和 ur5_six_axis_ident.py 相同的實驗設定（tests/test_analysis_lib.py 逐一比對）
GEAR_RATIO = 101
SAMPLE_HZ = 125.0
DT = 1.0 / SAMPLE_HZ
KT_OUT = GEAR_RATIO * 0.1350           # 文獻值 13.64（同單軸程式）；分析結果再乘 K_AXIS / KT_OUT
K_AXIS = (10.8, 12.03, 12.10, 9.31, 9.31, 9.31)   # 各軸換算比例：J0 11/4 砝碼、J1 J2 11/12 砝碼、J3～J5 暫定（101 × 0.0922）
SIX_POSE_DEG = (180.0, -90.0, 70.0, -70.0, -90.0, 0.0)   # 姿態 SIX（= ur5_six_axis_ident.POSES["SIX"]，窗口中心）
SPEED_LEVELS = [0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.16, 0.20]   # rad/s（同單軸；六軸同時動時 0.20 的法蘭線速度約 0.15 m/s）
N_MOTOR_REVS_WINDOW = 6        # 各軸窗口 6 個馬達圈 = 21.39°，中心 = 姿態角度


def _quiet(fn, *a, **k):
    import io, contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def window_bounds(center_deg, n_revs=N_MOTOR_REVS_WINDOW, gear_ratio=GEAR_RATIO):
    w = n_revs * 360.0 / gear_ratio
    return [(c - w / 2.0, c + w / 2.0) for c in center_deg]


def analyze_angle_window(csv_path, joint_index, kt_out, direction, speed_levels,
                         theta_a_deg, theta_b_deg, gear_ratio=GEAR_RATIO):
    """
    同 J0 定速：每一段取 target_qd 等於該檔速度、且實際角度落在窗口 [THETA_A, THETA_B] 內的樣本
    （窗口為整數個馬達圈，漣波在平均中抵銷）。以各段平均（實測 qd、tau）回歸
      tau = B·qd + C·direction        C = Tc + direction·H̄（H̄：窗口內撐住重力的平均力矩）
    ± 為以段為點的單輪回歸標準差。各段另記 target_moment 的平均（控制器的重力模型；未記錄時為 NaN），
    以及 tau、target_moment 對角度的斜率 [N·m/°]（窗口內重力的變化）。
    回傳 dict：segments、B、C、sd_B、sd_C、升降速趟分開的 B、C，與各段斜率的平均 slope_tau、slope_tm。
    """
    with open(csv_path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    def col(key):
        if not rows or key not in rows[0]:
            return np.full(len(rows), np.nan)
        return np.array([float(r[key]) if r.get(key) not in (None, "", "None") else np.nan for r in rows])

    q = np.degrees(col(f"actual_q_{joint_index}"))
    qd = col(f"actual_qd_{joint_index}")
    tqd = col(f"target_qd_{joint_index}")
    tau = col(f"actual_current_{joint_index}") * kt_out
    tm = col(f"target_moment_{joint_index}")
    t = col("timestamp")
    d = float(direction)
    in_win = (q >= theta_a_deg) & (q <= theta_b_deg)
    rev_deg = 360.0 / gear_ratio

    segments = []
    for v in speed_levels:
        on = np.abs(tqd - d * v) < 1e-4
        idx = np.where(on & in_win)[0]
        if len(idx) == 0:
            continue
        for r in np.split(idx, np.where(np.diff(idx) != 1)[0] + 1):
            if len(r) < 10:
                continue
            has_tm = bool(np.all(np.isfinite(tm[r])))
            segments.append(dict(speed=v, idx=r, t0=float(t[r[0]]), n=len(r),
                                 revs=float((q[r].max() - q[r].min()) / rev_deg),
                                 qd_mean=float(np.mean(qd[r])), tau_mean=float(np.mean(tau[r])),
                                 tm_mean=float(np.mean(tm[r])) if has_tm else float("nan"),
                                 slope_tau=float(np.polyfit(q[r], tau[r], 1)[0]),
                                 slope_tm=float(np.polyfit(q[r], tm[r], 1)[0]) if has_tm else float("nan")))
    segments.sort(key=lambda s: s["t0"])

    print(f"{'段':>3}{'速度':>7}{'樣本':>6}{'覆蓋馬達圈':>10}{'平均qd':>10}{'平均tau':>10}{'平均tm':>10}")
    for k, s in enumerate(segments):
        print(f"{k+1:3d}{s['speed']:7.3f}{s['n']:6d}{s['revs']:10.2f}{s['qd_mean']:10.4f}"
              f"{s['tau_mean']:10.3f}{s['tm_mean']:10.3f}")
    out = dict(segments=segments, q_deg=q, tau=tau, tm=tm, t=t)
    if len(segments) < 2:
        print("[提示] 有效段數少於 2（QUICK 只有 1 段），不做回歸。")
        return out

    x = np.array([s["qd_mean"] for s in segments])
    y = np.array([s["tau_mean"] for s in segments])
    X = np.column_stack([x, np.full(len(x), d)])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ coef
    dof = max(len(y) - 2, 1)
    sd = np.sqrt(np.diag(res @ res / dof * np.linalg.inv(X.T @ X)))
    out.update(B=float(coef[0]), C=float(coef[1]), sd_B=float(sd[0]), sd_C=float(sd[1]))
    print(f"B = {coef[0]:.3f} ± {sd[0]:.3f}，C = {coef[1]:.3f} ± {sd[1]:.3f}"
          f"（{len(y)} 段，± 為單輪回歸的標準差；C = Tc + 方向 × H̄）")
    # 升速趟、降速趟分開回歸（速度先升後降時）：兩者差異 = 時間或順序效應
    sp = [seg["speed"] for seg in segments]
    k = int(np.argmax(sp))
    if k + 1 < len(sp) and sp[k + 1] == sp[k]:
        k += 1                                        # 最高速有兩段時，第二段起算降速趟
    if k >= 2 and len(sp) - k >= 2:
        for name, sl in (("up", slice(0, k)), ("down", slice(k, None))):
            c, *_ = np.linalg.lstsq(X[sl], y[sl], rcond=None)
            out[f"B_{name}"], out[f"C_{name}"] = float(c[0]), float(c[1])
        print(f"升速趟 B = {out['B_up']:.3f}、C = {out['C_up']:.3f}；"
              f"降速趟 B = {out['B_down']:.3f}、C = {out['C_down']:.3f}")
    # tau、target_moment 對角度的斜率（各段直線擬合後平均）：窗口內重力的變化
    out["slope_tau"] = float(np.mean([s["slope_tau"] for s in segments]))
    out["slope_tm"] = float(np.mean([s["slope_tm"] for s in segments]))
    print(f"對角度斜率（各段平均）：tau {out['slope_tau']:+.4f}、target_moment {out['slope_tm']:+.4f} N·m/°")
    return out


def combine_directions(res_pos, res_neg, kt_out=KT_OUT, tm_min=2.0):
    """
    正轉（+1）、反轉（−1）的 analyze_angle_window 結果合併（兩者須為同一個姿態、同一個窗口）：
      Tc = (C₊ + C₋)/2，H̄ = (C₊ − C₋)/2，B = (B₊ + B₋)/2；± 由兩次單輪回歸的標準差合成。
    H̄：量到的窗口平均重力保持力矩（電流 × kt_out）；UP 的窗口中心為重力零點，H̄ 應約為 0（C₊ ≈ C₋）。
    tm_win：控制器 target_moment 的窗口平均（兩方向所有段）。
      K_mean  = kt_out × tm_win ÷ H̄（|tm_win| < tm_min 時不算，例如 UP）
      K_slope = kt_out × （target_moment 對角度的斜率）÷（tau 對角度的斜率）—— 兩方向平均，只用窗口內重力的變化
    兩者都假設控制器的重力模型正確，只作 J3 換算比例的參考（推測），不是校正。
    """
    for r, name in ((res_pos, "正轉"), (res_neg, "反轉")):
        if "C" not in r:
            raise ValueError(f"{name}的結果沒有回歸係數（有效段數少於 2）")
    cp, cn = res_pos["C"], res_neg["C"]
    sd_c = 0.5 * math.hypot(res_pos["sd_C"], res_neg["sd_C"])
    out = dict(B=0.5 * (res_pos["B"] + res_neg["B"]), sd_B=0.5 * math.hypot(res_pos["sd_B"], res_neg["sd_B"]),
               B_pos=res_pos["B"], B_neg=res_neg["B"],
               Tc=0.5 * (cp + cn), H=0.5 * (cp - cn), sd_Tc=sd_c, sd_H=sd_c)
    segs = res_pos["segments"] + res_neg["segments"]
    tm_win = float(np.mean([s["tm_mean"] for s in segs]))
    s_tau = float(np.mean([s["slope_tau"] for s in segs]))
    s_tm = float(np.mean([s["slope_tm"] for s in segs]))
    use_mean = math.isfinite(tm_win) and abs(tm_win) >= tm_min and abs(out["H"]) > 1e-9
    out.update(tm_win=tm_win, slope_tau=s_tau, slope_tm=s_tm,
               K_mean=kt_out * tm_win / out["H"] if use_mean else float("nan"),
               K_slope=kt_out * s_tm / s_tau if math.isfinite(s_tm) and abs(s_tau) > 1e-9 else float("nan"))
    print(f"[兩方向合併] B = {out['B']:.3f} ± {out['sd_B']:.3f}（正轉 {out['B_pos']:.3f}、反轉 {out['B_neg']:.3f}）")
    print(f"  正轉 C₊ = {cp:.3f}，反轉 C₋ = {cn:.3f}")
    print(f"  Tc = {out['Tc']:.3f} ± {sd_c:.3f}，窗口平均重力保持力矩 H̄ = {out['H']:+.3f} ± {sd_c:.3f} N·m"
          f"（電流 × {kt_out:.2f}；± 為單輪回歸的標準差合成）")
    if math.isfinite(tm_win):
        print(f"  控制器 target_moment 窗口平均 {tm_win:+.3f} N·m"
              + (f" → K_mean = {out['K_mean']:.2f} N·m/A" if use_mean
                 else f"（絕對值小於 {tm_min} N·m，不以平均值估換算比例）"))
        print(f"  對角度斜率 tau {s_tau:+.4f}、target_moment {s_tm:+.4f} N·m/° → K_slope = {out['K_slope']:.2f} N·m/A")
        print("  （換算比例為推測用：假設控制器的重力模型正確）")
    return out


def analyze_constvel(csv_path, center_deg=SIX_POSE_DEG, speeds=SPEED_LEVELS, k_axis=K_AXIS, joints=range(6)):
    """每軸：窗口內、target_qd = ±v 的段落分正反轉回歸，再合併。回傳 {j: dict(B, Tc, H, …)}（已乘 K_AXIS / KT_OUT）。"""
    win = window_bounds(center_deg)
    out = {}
    for j in joints:
        lo, hi = win[j]
        rp = _quiet(analyze_angle_window, csv_path, j, KT_OUT, +1, speeds, lo, hi)
        rn = _quiet(analyze_angle_window, csv_path, j, KT_OUT, -1, speeds, lo, hi)
        if "B" not in rp or "B" not in rn:
            out[j] = dict(n_pos=len(rp["segments"]), n_neg=len(rn["segments"]))
            continue
        c = _quiet(combine_directions, rp, rn)
        s = k_axis[j] / KT_OUT
        out[j] = dict(B=c["B"] * s, sd_B=c["sd_B"] * s, Tc=c["Tc"] * s, sd_Tc=c["sd_Tc"] * s, H=c["H"] * s,
                      B_pos=c["B_pos"] * s, B_neg=c["B_neg"] * s, n_pos=len(rp["segments"]), n_neg=len(rn["segments"]),
                      K_used=k_axis[j])
    return out


def summary_lines(mode, res):
    lines = []
    if mode == "CONSTVEL":
        lines.append(f"{'軸':>3}{'B':>10}{'±':>7}{'Tc':>9}{'±':>7}{'H̄':>9}{'段數(正/反)':>13}  K")
        for j, r in res.items():
            if "B" not in r:
                lines.append(f"J{j}  段數不足（正 {r['n_pos']}、反 {r['n_neg']}）")
                continue
            lines.append(f"J{j} {r['B']:9.3f}{r['sd_B']:7.3f}{r['Tc']:9.3f}{r['sd_Tc']:7.3f}{r['H']:+9.3f}"
                         f"{r['n_pos']:>7}/{r['n_neg']:<5}  {r['K_used']}")
    else:
        for j, r in res.items():
            lines.append(f"J{j}（K {r['K_used']}）：")
            if not r["per"]:
                lines.append("   沒有結果（每個條件每個方向至少要 2 段；QUICK 只驗證動作，不算 J）")
            for ci in sorted(r["per"]):
                f, A = r["conds"][ci]
                p, n = r["per"][ci].get("pos", {}), r["per"][ci].get("neg", {})
                jm = p.get("Jm") or n.get("Jm")
                lines.append(f"   {f:.2f} Hz A={A:.3f}: J+ {p.get('J', float('nan')):.4f}±{p.get('se', float('nan')):.4f}"
                             f"  J- {n.get('J', float('nan')):.4f}±{n.get('se', float('nan')):.4f}"
                             f"  J_model {jm if jm is None else round(jm, 4)}")
    return lines
