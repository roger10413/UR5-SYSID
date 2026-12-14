"""
取放情境：搬運段定速分析、上機後的動作檢查、全週期回歸
================================================================

原在 ur5_pick_place_ident.py 第四部分，算式一字未改。run_check 需要規劃（moves、poses、windows）：
新資料讀上機時存的 plan.json，舊資料由 analysis/analyze_run.py 用上機程式的規劃函式重算並核對 program.script。

★ 這個資料夾（analysis/lib/）只放離線分析：不連線、不送指令。上機程式（robot/）只在跑的當下需要時 import：
  - ur5_six_axis_warmup.py：每批的定速回歸（constvel_fit.analyze_constvel）、B30 換算（warmup_fit.compensate）、
    暖機完成判定（warmup_fit.temperature_settled、temp_rates）與 B30 變化紀錄（warmup_fit.b30_spread）
  - ur5_pick_place_ident.py：跑完的動作檢查（pick_place_fit.trim_approach、run_check）
  改這幾個函式會改到上機時的判斷：要跑 tests/，3080 也要 git pull。其他函式只有分析端用。
  本資料夾不得 import robot/ 的程式；和上機程式重複的常數由 tests/test_analysis_lib.py 逐一比對。
"""

import math
from itertools import permutations

import numpy as np

from arm_model import fk_frames, flange_pos, gravity_torque, rigid_body_torque
from constvel_fit import K_AXIS


V_MIN_PLATEAU = 0.003         # 定速段最低速度 [rad/s]（比這低的軸、段不用）   # = ur5_pick_place_ident.V_MIN_PLATEAU（窗口規劃也用）
FULL_CYCLE_VMIN = 0.01        # 全週期回歸只用 |qd| 大於此值的樣本 [rad/s]

# 取放的指標（12/14 起）：各速度的摩擦力矩 τ_f（friction_levels，直接量、不回歸）與 Tc；B 只有 J0 當指標。
# J1～J5 跟著 J0 一起動（J1、J3、J4 速度為 J0 的約 0.32 倍，J2 約 0.4 倍，J5 約 0.6 倍；J0 受混疊限制最快 0.30），
# B·Δv 在總力矩中佔比小，斜率 B 會把力矩的小差異放大 3～8 倍；六軸定速自己在低速段算的 B，
# 9 次量測（11/26～12/10，不含冷機那次）的變異係數 4～11%（J1 9.5%、J5 10.9%），Tc 只有 0.7～2.1%。
# 12/10（有前後六軸夾住的 2 次）：同一個速度直接比 τ_f，取放和六軸差平均 0.3～1.4%（92 檔有 83 檔在 ±2% 內）；
# 同一速度範圍回歸的 B 卻差 J4 +22～41%、J3 +10～13%，其他軸在 15% 以內。
B_JOINTS = (0,)
PAIR_MAX_GAP_S = 120.0        # 正、反轉段相隔超過這個秒數就不配對（12/10 同一循環的去程、回程相隔 8～34 s）


def _pair_by_time(sp, sn, max_gap_s=PAIR_MAX_GAP_S):
    """
    同一速度檔的正、反轉段一對一配對：取總時間差最小的配法（= 同一循環相鄰的去程、回程），相隔超過 max_gap_s 的丟掉。
    資料完整時等於依時間第 k 個配第 k 個；少了一段時不會跨到別的循環（同一檔升速、降速各跑一次，可能相隔幾分鐘，
    兩個方向一起變的電流在那段時間內不會抵銷）。回傳 [(正轉段, 反轉段)]，依正轉段時間排序。
    """
    if not sp or not sn:
        return []
    a, b = (sp, sn) if len(sp) <= len(sn) else (sn, sp)
    best, best_cost = None, math.inf
    for perm in permutations(range(len(b)), len(a)):       # 每檔每方向只有幾段，窮舉即可
        cost = sum(abs(a[i]["t0"] - b[k]["t0"]) for i, k in enumerate(perm))
        if cost < best_cost:
            best, best_cost = perm, cost
    pairs = [(a[i], b[k]) if a is sp else (b[k], a[i]) for i, k in enumerate(best)]
    return sorted((p for p in pairs if abs(p[0]["t0"] - p[1]["t0"]) <= max_gap_s), key=lambda p: p[0]["t0"])


def friction_levels(segs, rel_tol=0.01, max_gap_s=PAIR_MAX_GAP_S):
    """
    各速度檔的摩擦力矩（直接量、不回歸）：目標速度 |v| 相對差 < rel_tol 的定速段算同一檔，
    正、反轉段依時間一對一配對（_pair_by_time），τ_f = (τ₊ − τ₋)/2。
    兩個方向在窗口內走的是同一條關節空間直線，窗口平均的重力保持力矩相同，相減就抵銷（同 analyze_transfer 的 H̄）。
    回傳 [dict(v=目標速度, speed=配對段 |actual_qd| 平均, tauf, se, spread, n=配對數)]，依速度排序；配不到對的檔不列。
    se = 配對間標準差 ÷ √配對數（只有 1 對 → NaN；2 對時自由度只有 1，se = 兩對的差 / 2）；spread = 各對最大 − 最小。
    比較、查表、顯示一律用目標速度 v：RTDE 的 actual_qd 平均在低速偏高（12/10 取放 0.01 rad/s 檔 +5～18%），
    而窗口內 Δq/Δt 和目標速度差不到 0.05%。speed 只留作紀錄。
    """
    groups = []
    for s in sorted(segs, key=lambda s: abs(s["v"])):
        if groups and abs(abs(s["v"]) - groups[-1][0]) <= rel_tol * groups[-1][0]:
            groups[-1][1].append(s)
        else:
            groups.append([abs(s["v"]), [s]])
    out = []
    for _, g in groups:
        sp = sorted((s for s in g if s["d"] > 0), key=lambda s: s["t0"])
        sn = sorted((s for s in g if s["d"] < 0), key=lambda s: s["t0"])
        pairs = _pair_by_time(sp, sn, max_gap_s)
        m = len(pairs)
        if m == 0:
            continue
        used = [s for p in pairs for s in p]
        tf = np.array([0.5 * (a["tau_mean"] - b["tau_mean"]) for a, b in pairs])
        out.append(dict(v=float(np.mean([abs(s["v"]) for s in used])),
                        speed=float(np.mean([abs(s["qd_mean"]) for s in used])),
                        tauf=float(tf.mean()), se=float(tf.std(ddof=1) / math.sqrt(m)) if m > 1 else float("nan"),
                        spread=float(tf.max() - tf.min()), n=m))
    return out


def load_csv(csv_path):
    import pandas as pd
    return pd.read_csv(csv_path)


def plateau_segments(D, j, window, v_min=V_MIN_PLATEAU, tol=1e-4, min_n=10):
    """
    第 j 軸在窗口 (lo, hi) [deg] 內的定速段：target_qd 連續保持同一個值（|差| < tol）且 |target_qd| ≥ v_min，
    而且這一段的實際角度要完整涵蓋窗口（窗口是整數個馬達圈，漣波才會在平均中抵銷）。
    回傳 [dict(v=目標速度, d=方向, qd_mean, tau_mean, n, t0)]，tau = 電流 × K_AXIS[j]。
    """
    lo, hi = window
    tqd = D[f"target_qd_{j}"].to_numpy()
    q = np.degrees(D[f"actual_q_{j}"].to_numpy())
    qd = D[f"actual_qd_{j}"].to_numpy()
    tau = D[f"actual_current_{j}"].to_numpy() * K_AXIS[j]
    t = D["timestamp"].to_numpy()
    flat = np.r_[False, np.abs(np.diff(tqd)) < tol] & (np.abs(tqd) >= v_min)
    segs = []
    idx = np.flatnonzero(flat)
    if len(idx) == 0:
        return segs
    for r in np.split(idx, np.flatnonzero(np.diff(idx) != 1) + 1):
        if len(r) < min_n:
            continue
        qq = q[r]
        if qq.min() > lo or qq.max() < hi:            # 沒有完整涵蓋窗口
            continue
        w = r[(qq >= lo) & (qq <= hi)]
        if len(w) < min_n:
            continue
        segs.append(dict(v=float(np.median(tqd[r])), d=int(np.sign(np.median(tqd[r]))), qd_mean=float(qd[w].mean()),
                         tau_mean=float(tau[w].mean()), n=len(w), t0=float(t[w[0]])))
    return segs


def _fit_direction(segs, d):
    x = np.array([s["qd_mean"] for s in segs]); y = np.array([s["tau_mean"] for s in segs])
    X = np.column_stack([x, np.full(len(x), float(d))])
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ c
    dof = max(len(y) - 2, 1)
    sd = np.sqrt(np.diag(res @ res / dof * np.linalg.inv(X.T @ X)))
    return float(c[0]), float(c[1]), float(sd[0]), float(sd[1]), float(np.sqrt(res @ res / dof))


def analyze_transfer(csv_path_or_df, windows, joints=range(6), min_segs=3):
    """
    搬運段定速分析：每軸正反方向各自回歸 tau = B·qd + C·方向，再合併
      B = (B₊ + B₋)/2，Tc = (C₊ + C₋)/2，H̄ = (C₊ − C₋)/2（窗口平均重力保持力矩）。
    另外列各速度檔的摩擦力矩 levels（friction_levels，不回歸）：12/14 起取放的健康指標用這個與 Tc（B 只有 J0）。
    回傳 {j: dict(B, sd_B, Tc, sd_Tc, H, B_pos, B_neg, n_pos, n_neg, v_range, rms, segments, levels)}
    或 {j: dict(skip=原因, …)}（定速段不足時仍附 levels）。
    """
    D = load_csv(csv_path_or_df) if isinstance(csv_path_or_df, str) else csv_path_or_df
    out = {}
    for j in joints:
        if windows[j] is None:
            out[j] = dict(skip="沒有定速窗口（取放中幾乎不動，或行程不到 1 個馬達圈）"); continue
        segs = plateau_segments(D, j, windows[j])
        sp, sn = [s for s in segs if s["d"] > 0], [s for s in segs if s["d"] < 0]
        if len(sp) < min_segs or len(sn) < min_segs:
            out[j] = dict(skip=f"定速段不足（正 {len(sp)}、反 {len(sn)}，各需 ≥ {min_segs}）", n_pos=len(sp), n_neg=len(sn),
                          levels=friction_levels(segs))
            continue
        bp, cp, sbp, scp, rp = _fit_direction(sp, +1)
        bn, cn, sbn, scn, rn = _fit_direction(sn, -1)
        vs = [abs(s["qd_mean"]) for s in segs]
        out[j] = dict(B=0.5 * (bp + bn), sd_B=0.5 * math.hypot(sbp, sbn), Tc=0.5 * (cp + cn), sd_Tc=0.5 * math.hypot(scp, scn),
                      H=0.5 * (cp - cn), B_pos=bp, B_neg=bn, n_pos=len(sp), n_neg=len(sn), v_range=(min(vs), max(vs)),
                      rms=0.5 * (rp + rn), segments=segs, levels=friction_levels(segs))
    return out


def trim_approach(D, poses, tol_deg=0.05):
    """
    剪掉第一次到達 A 上方（六軸都在 tol_deg 內）之前的樣本，回傳 (D, 剪掉的筆數)；找不到 A 上方就原樣回傳。
    開頭「從目前位置慢速移到 A 上方」的 movej 不是搬運：從 SIX 出發時它會整段掃過 J2、J3 的窗口，
    被當成多一次搬運（12/10 QUICK 的 J2、J3 動作檢查 FAIL，搬運段回歸也會混進這一段）。
    """
    Q = np.degrees(np.column_stack([D[f"actual_q_{j}"].to_numpy() for j in range(6)]))
    at = np.flatnonzero(np.abs(Q - np.array(poses["A_up"])).max(axis=1) < tol_deg)
    if len(at) == 0 or at[0] == 0:
        return D, 0
    return D.iloc[int(at[0]):].reset_index(drop=True), int(at[0])


def run_check(csv_path_or_df, moves, poses, windows, step=5, qd_rel_tol=0.02, pose_tol_deg=0.2, xy_tol_m=0.002):
    """
    上機後的動作檢查（QUICK 跑完就看這個決定能不能往 MID、FULL 走），回傳 (ok, lines)：
    1. 搬運段定速段：每軸、每方向抓到的段數 = 規劃的搬運次數；每段 target_qd 和規劃的定速段速度相差 < qd_rel_tol。
       （程式靠「target_qd 固定」找定速段；抓不到就表示控制器的 movej 速度曲線不是規劃的梯形。）
    2. 取放停留姿態：A、B 下方停留時的實際角度和程式 IK 算的下方姿態相差 < pose_tol_deg（控制器選的 IK 解相同）。
    3. 下降、上升是垂直的：在兩站附近、低於上方高度、而且 J0 停在該站角度（movel 時 J0 不動）的樣本，
       法蘭水平偏移 < xy_tol_m。（只看高度會把「往較低一站搬運」的開頭也算進來。）
    """
    D = load_csv(csv_path_or_df) if isinstance(csv_path_or_df, str) else csv_path_or_df
    D, _ = trim_approach(D, poses)                            # 開頭移到 A 上方那段不算搬運
    lines, ok = [], True
    mj = [m for m in moves if m["kind"] == "movej"]
    for j in range(6):
        if windows[j] is None:
            continue
        segs = plateau_segments(D, j, windows[j])
        plan = {d: sorted(abs(m["qd_plateau"][j]) for m in mj if m["d"] == d) for d in (+1, -1)}
        sgn = 1 if (poses["B_up"][j] - poses["A_up"][j]) > 0 else -1          # A→B 時第 j 軸的轉向
        got = {d: sorted(abs(s["v"]) for s in segs if s["d"] == d * sgn) for d in (+1, -1)}
        good = all(len(got[d]) == len(plan[d]) for d in (+1, -1))
        err = max([abs(g - p) / p for d in (+1, -1) for g, p in zip(got[d], plan[d])] + [0.0]) if good else float("nan")
        good = good and err < qd_rel_tol
        ok &= good
        lines.append(f"[{'OK' if good else 'FAIL'}] J{j} 定速段 A→B {len(got[1])}/{len(plan[1])}、B→A {len(got[-1])}/{len(plan[-1])} 段，"
                     f"target_qd 與規劃最大相差 {err * 100:.2f}%")
    Q = np.column_stack([D[f"actual_q_{j}"].to_numpy() for j in range(6)])[::step]
    TQD = np.column_stack([D[f"target_qd_{j}"].to_numpy() for j in range(6)])[::step]
    P =np.array([fk_frames(q)[6][:3, 3] for q in Q])
    for name in ("A", "B"):
        up, dn = np.array(flange_pos(poses[name + "_up"])), np.array(flange_pos(poses[name + "_down"]))
        near = np.linalg.norm(P[:, :2] - up[:2], axis=1) < 0.05
        j0_here = np.abs(np.degrees(Q[:, 0]) - poses[name + "_up"][0]) < 0.05
        low = near & j0_here & (P[:, 2] < up[2] - 0.005)
        still = low & (np.abs(TQD).max(axis=1) < 1e-4) & (P[:, 2] < dn[2] + 0.005)
        if still.sum() == 0:
            ok = False; lines.append(f"[FAIL] {name} 找不到下方停留的樣本"); continue
        dq = np.abs(np.degrees(np.median(Q[still], axis=0)) - np.array(poses[name + "_down"])).max()
        xy = np.linalg.norm(P[low, :2] - up[:2], axis=1).max()
        g1, g2 = dq < pose_tol_deg, xy < xy_tol_m
        ok &= bool(g1 and g2)
        lines.append(f"[{'OK' if g1 else 'FAIL'}] {name} 下方停留姿態和程式 IK 最大相差 {dq:.3f}°（須 < {pose_tol_deg}°）")
        lines.append(f"[{'OK' if g2 else 'FAIL'}] {name} 下降、上升的法蘭水平偏移最大 {xy * 1000:.2f} mm（須 < {xy_tol_m * 1000:.0f} mm）")
    return ok, lines


def analyze_full_cycle(csv_path_or_df, payload_kg, joints=range(6), v_min=FULL_CYCLE_VMIN, step=1):
    """
    全週期回歸（參考，含 movel 取放段與加減速）：
      y_j = 電流 × K_j − 名目剛體力矩_j(q, qd, target_qdd)
      y_j = J_r·qdd_j + B·qd_j + Tc·sign(qd_j) + c₀ + c₁·g_j(q)
    J_r：轉子＋對角慣量誤差；c₀、c₁·g_j：重力模型的偏差。只用 |qd_j| > v_min 的樣本（離開低速、靜止區）。
    假設摩擦對速度是直線 —— 手腕在低速是彎的（11/26），結果只當參考，和定速分析比。
    """
    D = load_csv(csv_path_or_df) if isinstance(csv_path_or_df, str) else csv_path_or_df
    D = D.iloc[::step].reset_index(drop=True)
    Q = D[[f"actual_q_{j}" for j in range(6)]].to_numpy()
    QD = D[[f"actual_qd_{j}" for j in range(6)]].to_numpy()
    if all(f"target_qdd_{j}" in D for j in range(6)) and D[[f"target_qdd_{j}" for j in range(6)]].notna().all().all():
        QDD = D[[f"target_qdd_{j}" for j in range(6)]].to_numpy()
    else:
        QDD = np.gradient(D[[f"target_qd_{j}" for j in range(6)]].to_numpy(), D["timestamp"].to_numpy(), axis=0)
    moving = np.any(np.abs(QD) > v_min, axis=1)
    TRB = np.zeros_like(Q); G = np.zeros_like(Q)
    for k in np.flatnonzero(moving):
        TRB[k] = rigid_body_torque(Q[k], QD[k], QDD[k], payload_kg)
        G[k] = gravity_torque(Q[k], payload_kg)
    out = {}
    for j in joints:
        m = np.abs(QD[:, j]) > v_min
        if m.sum() < 50:
            out[j] = dict(skip=f"動作樣本不足（{int(m.sum())}）"); continue
        y = D[f"actual_current_{j}"].to_numpy()[m] * K_AXIS[j] - TRB[m, j]
        X = np.column_stack([QDD[m, j], QD[m, j], np.sign(QD[m, j]), np.ones(m.sum()), G[m, j]])
        c, *_ = np.linalg.lstsq(X, y, rcond=None)
        res = y - X @ c
        dof = max(len(y) - X.shape[1], 1)
        sd = np.sqrt(np.diag(res @ res / dof * np.linalg.pinv(X.T @ X)))
        out[j] = dict(J_r=float(c[0]), sd_J_r=float(sd[0]), B=float(c[1]), sd_B=float(sd[1]), Tc=float(c[2]),
                      sd_Tc=float(sd[2]), c0=float(c[3]), c1=float(c[4]), n=int(m.sum()), rms=float(np.sqrt(res @ res / dof)))
    return out


def _pm(x, se, nd=3):
    return f"{x:.{nd}f}" + (f"±{se:.{nd}f}" if math.isfinite(se) else "")


def _level_str(x, n_max):
    """一個速度檔：目標速度與 τ_f。2 對只印兩對的差（自由度 1，不印標準誤，免得 ±0.000 看起來很準）；3 對以上印 ± 標準誤。"""
    s = f"{x['v']:.3f}: " + (_pm(x["tauf"], x["se"]) if x["n"] >= 3 else f"{x['tauf']:.3f}")
    if x["n"] == 2:
        s += f"（差 {x['spread']:.3f}）"
    if x["n"] < n_max:
        s += f"（只有 {x['n']} 對）"
    return s


def summary_lines(res_t, res_f, windows, b_joints=B_JOINTS):
    """
    取放的文字結果：搬運段 Tc（六軸都列）、B（只列 b_joints，其他軸放在「參考」一行），
    再列各速度檔的摩擦力矩 τ_f（健康指標用這個和 Tc，和取放自己的基準比）。速度一律印目標速度（見 friction_levels）。
    """
    lines = ["搬運段定速分析（主要結果；± 為以段為點的回歸標準差）",
             f"{'軸':>3}{'窗口 [deg]':>20}{'Tc':>8}{'±':>7}{'H̄':>8}{'B':>9}{'±':>7}{'段數(正/反)':>12}{'速度範圍 [rad/s]':>18}"]
    ref_b = []
    for j in range(6):
        r = res_t.get(j, {})
        w = windows[j]
        ws = f"{w[0]:.1f}～{w[1]:.1f}" if w else "—"
        if "B" not in r:
            lines.append(f"J{j} {ws:>19}  {r.get('skip', '未分析')}")
            continue
        b, sb = (f"{r['B']:9.3f}", f"{r['sd_B']:7.3f}") if j in b_joints else (f"{'—':>9}", f"{'—':>7}")
        if j not in b_joints:
            ref_b.append(f"J{j} {r['B']:.2f}±{r['sd_B']:.2f}")
        lines.append(f"J{j} {ws:>19}{r['Tc']:8.3f}{r['sd_Tc']:7.3f}{r['H']:+8.3f}{b}{sb}"
                     f"{r['n_pos']:>7}/{r['n_neg']:<4}{r['v_range'][0]:>10.3f}～{r['v_range'][1]:.3f}")
    if ref_b:
        lines.append("B 只列 " + "、".join(f"J{j}" for j in b_joints) + "：其他軸跟著 J0 動，B·Δv 佔比小或速度範圍較窄，"
                     "斜率 B 會把力矩的小差異放大 3～8 倍，只當參考：" + "、".join(ref_b))
    lv_lines = []
    for j in range(6):
        lv = res_t.get(j, {}).get("levels") or []
        if lv:
            n_max = max(x["n"] for x in lv)
            lv_lines.append(f"J{j}  " + "  ".join(_level_str(x, n_max) for x in lv))
    if lv_lines:
        lines += ["", "各速度的摩擦力矩 τ_f = (τ₊ − τ₋)/2 [N·m]（直接量、不回歸；格式「目標速度 [rad/s]: τ_f」，"
                  "每檔 2 對時括號是兩對的差、3 對以上為 ± 標準誤）"] + lv_lines
    if res_f:
        lines += ["", "全週期回歸（參考；扣名目剛體模型，tau = J_r·qdd + B·qd + Tc·sign(qd) + 重力修正）",
                  f"{'軸':>3}{'J_r':>9}{'±':>7}{'B':>9}{'±':>7}{'Tc':>8}{'±':>7}{'樣本':>8}{'rms':>8}"]
        for j in range(6):
            r = res_f.get(j, {})
            if "B" not in r:
                lines.append(f"J{j}  {r.get('skip', '未分析')}"); continue
            lines.append(f"J{j} {r['J_r']:9.3f}{r['sd_J_r']:7.3f}{r['B']:9.3f}{r['sd_B']:7.3f}{r['Tc']:8.3f}{r['sd_Tc']:7.3f}"
                         f"{r['n']:8d}{r['rms']:8.3f}")
    return lines
