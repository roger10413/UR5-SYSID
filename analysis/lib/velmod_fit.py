"""
速度調變慣量回歸（六軸 VELMOD）
================================================================

analyze_j3_velocity_modulation 與其輔助函式原在 ur5_j3_velocity_modulation_ident.py（以 joint_index 參數化）；
joint_conditions、gravity_compensated_csv、analyze_velmod 原在 ur5_six_axis_ident.py。算式一字未改。

★ 這個資料夾（analysis/lib/）只放離線分析：不連線、不送指令。上機程式（robot/）只在跑的當下需要時 import：
  - ur5_six_axis_warmup.py：每批的定速回歸（constvel_fit.analyze_constvel）、B30 換算（warmup_fit.compensate）、
    暖機完成判定（warmup_fit.temperature_settled、temp_rates）與 B30 變化紀錄（warmup_fit.b30_spread）
  - ur5_pick_place_ident.py：跑完的動作檢查（pick_place_fit.trim_approach、run_check）
  改這幾個函式會改到上機時的判斷：要跑 tests/，3080 也要 git pull。其他函式只有分析端用。
  本資料夾不得 import robot/ 的程式；和上機程式重複的常數由 tests/test_analysis_lib.py 逐一比對。
"""

import csv
import math
import os

import numpy as np

from arm_model import gravity_torque
from constvel_fit import DT, GEAR_RATIO, K_AXIS, KT_OUT, _quiet


# 和 ur5_six_axis_ident.py 相同的調變條件（tests/test_analysis_lib.py 逐一比對）
TIERS = [(1.0, "L"), (2.0, "L"), (3.0, "L"), (2.0, "S"), (1.0, "S"), (3.0, "S")]   # 六個條件：基準頻率 × 振幅檔（同單軸順序）
FREQ_OFFSET = (-0.50, 0.00, +0.25, -0.25, +0.75, +0.50)   # 各軸頻率 = 基準 + 偏移；J1 維持 1、2、3 Hz 方便和單軸比
V_CRUISE = (0.10, 0.10, 0.10, 0.15, 0.15, 0.15)           # 巡航速度 [rad/s]；手腕提高，最低速度離開低速區（11/19 手腕 J 為負）
AMP = {"L": (0.04, 0.04, 0.04, 0.06, 0.06, 0.06),          # 速度振幅 [rad/s]
       "S": (0.02, 0.02, 0.02, 0.03, 0.03, 0.03)}


def joint_conditions(j, tiers=TIERS, offsets=FREQ_OFFSET, amp=AMP):
    """第 j 軸在各條件的 (頻率, 振幅)。"""
    return [(f + offsets[j], amp[a][j]) for f, a in tiers]


def _runs(mask):
    idx = np.where(mask)[0]
    return np.split(idx, np.where(np.diff(idx) != 1)[0] + 1) if len(idx) else []


def _fit_sine(t, y, f, tc):
    """固定頻率 f：y ≈ c0 + c1·cos(ω(t − tc)) + c2·sin(ω(t − tc))。回傳 (係數, 殘差 RMS)。"""
    x = t - tc
    w = 2.0 * math.pi * f
    A = np.column_stack([np.ones_like(x), np.cos(w * x), np.sin(w * x)])
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return c, float(np.sqrt(np.mean((y - A @ c) ** 2)))


def _refine_freq(t, y, f0, tc, rel=0.1, n_grid=201):
    """在 f0·(1 ± rel) 內找殘差最小的頻率（格點 + 對殘差平方做拋物線內插）。"""
    fs = np.linspace(f0 * (1 - rel), f0 * (1 + rel), n_grid)
    e2 = np.array([_fit_sine(t, y, f, tc)[1] ** 2 for f in fs])
    i = int(np.argmin(e2))
    if 0 < i < n_grid - 1:
        den = e2[i - 1] - 2 * e2[i] + e2[i + 1]
        if den > 0:
            return float(fs[i] + 0.5 * (e2[i - 1] - e2[i + 1]) / den * (fs[1] - fs[0]))
    return float(fs[i])


def find_modulation_segments(t, tq, v_cruise, conditions, dt, skip_s=0.06, trim_s=0.06, tol=3e-3):
    """
    tq：運動方向的目標速度。每次「目標速度 > 巡航速度的 1/10」的連續區段中（調變時最低速度
    V_CRUISE − A 不會低於此門檻，一段不會被切開；movej 回程方向相反，不會被選入）：
      調變起點 = 到達巡航速度後，目標速度第一次偏離巡航速度的前一個樣本；
      以起點後 1 s 擬合各條件的頻率與振幅，取吻合者（頻率差 < 10%、振幅差 < 25%）；
      調變終點 = 目標速度第一次偏離擬合正弦超過 tol 的樣本（stopj 開始，或角度保護觸發）。
    分析區段去掉開頭 skip_s、結尾 trim_s 秒。回傳 (段清單, 無法配對的區段數)。
    """
    segs, skipped = [], 0
    n_skip, n_trim, n_1s = int(round(skip_s / dt)), int(round(trim_s / dt)), int(round(1.0 / dt))
    for r in _runs(tq > 0.1 * v_cruise):
        x, tr = tq[r], t[r]
        cr = np.flatnonzero(np.abs(x - v_cruise) < 1e-6)
        if len(cr) == 0:
            continue
        dv = np.flatnonzero(np.abs(x[cr[0]:] - v_cruise) > 1e-4)
        if len(dv) == 0:
            continue                                            # 只有定速、沒有調變
        i_s = cr[0] + dv[0] - 1
        j0 = i_s + 1                                            # 擬合從調變後第一個樣本起，不受起點轉折影響
        n1 = min(len(r) - j0, n_1s)
        best = None
        for ci, (f, amp) in enumerate(conditions):
            fr = _refine_freq(tr[j0:j0 + n1], x[j0:j0 + n1], f, tr[i_s])
            c, rms = _fit_sine(tr[j0:j0 + n1], x[j0:j0 + n1], fr, tr[i_s])
            a_fit = math.hypot(c[1], c[2])
            if abs(fr / f - 1) < 0.1 and abs(a_fit / amp - 1) < 0.25 and (best is None or rms < best[2]):
                best = (ci, fr, rms, c)
        if best is None:
            skipped += 1
            continue
        ci, fr, _, c = best
        w = 2.0 * math.pi * fr
        xx = tr[j0:] - tr[i_s]
        model = c[0] + c[1] * np.cos(w * xx) + c[2] * np.sin(w * xx)
        bad = np.flatnonzero(np.abs(x[j0:] - model) > tol)
        i_e = j0 + (int(bad[0]) if len(bad) else len(r) - j0)
        fr = _refine_freq(tr[j0:i_e], x[j0:i_e], fr, tr[i_s], rel=0.01)
        c, rms = _fit_sine(tr[j0:i_e], x[j0:i_e], fr, tr[i_s])
        k0, k1 = i_s + n_skip, i_e - n_trim
        if k1 - k0 < n_1s:
            skipped += 1
            continue
        segs.append(dict(cond=ci, idx=r[k0:k1], run_start=int(r[0]), freq=fr, amp=math.hypot(c[1], c[2]),
                         n_cycles=(tr[i_e - 1] - tr[i_s]) * fr, target_rms=rms))
    return segs, skipped


def _fit_kinematics(t, y, f, n_harm=3, poly=3):
    """
    以「三次多項式 + 調變頻率的 1～n_harm 次諧波」擬合角度 y(t)，解析微分得到速度、加速度。
    角度量測雜訊約 2e-5 rad，直接數值二次微分的雜訊會使回歸的 J 偏低（迴歸變數含誤差）；
    擬合後的加速度幾乎沒有雜訊。回傳 (v, a, 調變頻率的速度相量, 加速度振幅, 擬合殘差 RMS)。
    """
    x = t - 0.5 * (t[0] + t[-1])
    w = 2.0 * math.pi * f
    z = np.zeros_like(x)
    cols = [x ** p for p in range(poly + 1)]
    d1 = [p * x ** (p - 1) if p >= 1 else z for p in range(poly + 1)]
    d2 = [p * (p - 1) * x ** (p - 2) if p >= 2 else z for p in range(poly + 1)]
    for k in range(1, n_harm + 1):
        wk = k * w
        cs, sn = np.cos(wk * x), np.sin(wk * x)
        cols += [cs, sn]
        d1 += [-wk * sn, wk * cs]
        d2 += [-wk ** 2 * cs, -wk ** 2 * sn]
    A = np.column_stack(cols)
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    cc, cs1 = c[poly + 1], c[poly + 2]                           # 角度的 cos、sin 係數（基頻）
    v_ph = w * cs1 + 1j * w * cc                                  # 速度相量（y = Re(Y·e^{jωx})）
    return (np.column_stack(d1) @ c, np.column_stack(d2) @ c, v_ph, w ** 2 * math.hypot(cc, cs1),
            float(np.sqrt(np.mean((y - A @ c) ** 2))))


def _ripple_names(k_ripple, only=None):
    ks = range(1, k_ripple + 1) if only is None else only
    return [n for k in ks for n in (f"c{k}", f"s{k}")]


def _solve_normal(XtX, Xty, sel):
    """XtX、Xty：全部欄位的 XᵀX、Xᵀy；sel：使用的欄位索引。"""
    sel = np.asarray(sel)
    return np.linalg.solve(XtX[np.ix_(sel, sel)], Xty[sel])


def _hac_cov(Xs, es, XtX, lag):
    """係數的共變異數，考慮段內殘差自相關（Bartlett 權重、最大延遲 lag 個樣本，段與段之間視為獨立）：
    Var = (XᵀX)⁻¹ S (XᵀX)⁻¹，S = Σ_段 Σ_|l|≤lag (1 − |l|/(lag+1)) Σ_t z_t z_{t−l}ᵀ，z_t = x_t·e_t。"""
    S = np.zeros_like(XtX)
    for X, e in zip(Xs, es):
        Z = X * e[:, None]
        S += Z.T @ Z
        for l in range(1, min(lag, len(e) - 1) + 1):
            G = Z[l:].T @ Z[:-l]
            S += (1.0 - l / (lag + 1.0)) * (G + G.T)
    Ai = np.linalg.inv(XtX)
    return Ai @ S @ Ai


def _wls(X, y, se):
    W = 1.0 / np.asarray(se) ** 2
    cov = np.linalg.inv((X.T * W) @ X)
    return cov @ ((X.T * W) @ y), np.sqrt(np.diag(cov))


def _fit_target_moment(cs, tm, tqdd, tq, q):
    """
    控制器模型（運動方向）：target_moment = J_model·target_qdd + B_model·target_qd + G_s·sin q + G_c·cos q + 各段常數。
    target_moment 由控制器以目標軌跡算出、沒有量測雜訊，不另估標準差；改列殘差 RMS，
    殘差大表示 target_moment 還含有此式以外的成分。有效樣本不足時回傳 J_model = None。
    """
    Xs, ys = [], []
    for g, sg in enumerate(cs):
        ii = sg["idx"][np.isfinite(tm[sg["idx"]]) & np.isfinite(tqdd[sg["idx"]])]
        if len(ii) < 10:
            continue
        D = np.zeros((len(ii), len(cs)))
        D[:, g] = 1.0
        Xs.append(np.column_stack([tqdd[ii], tq[ii], np.sin(q[ii]), np.cos(q[ii]), D]))
        ys.append(tm[ii])
    if not Xs:
        return dict(J_model=None, B_model=None, model_resid_rms=None, model_n=0)
    X, y = np.vstack(Xs), np.concatenate(ys)
    X = X[:, np.r_[[True] * 4, np.any(X[:, 4:] != 0, axis=0)]]   # 去掉沒有資料的段
    p, *_ = np.linalg.lstsq(X, y, rcond=None)
    return dict(J_model=float(p[0]), B_model=float(p[1]),
                model_resid_rms=float(np.sqrt(np.mean((y - X @ p) ** 2))), model_n=int(len(y)))


def analyze_j3_velocity_modulation(csv_path, joint_index, kt_out, direction, conditions, v_cruise,
                                   gear_ratio=GEAR_RATIO, dt=DT, k_ripple=24, skip_s=0.06, trim_s=0.06,
                                   hac_s=0.25):
    """
    每段調變區段（見 find_modulation_segments）：角度以多項式 + 諧波擬合得到速度 v、加速度 a。
    每個條件分開回歸（運動方向的力矩）：
        tau = J·a + B·v + C·v² + 漣波(馬達角 1～k_ripple 次) + 各段常數 + G_s·sin q + G_c·cos q
    重力項用實際角度 q（含調變造成的角度振盪），兩個係數同一條件各段共用。
    ± 為考慮段內殘差自相關（最大延遲 hac_s 秒）的回歸係數標準差。
    並以不同模型寫法重算 J（無漣波項、只取主要諧波、無 v²、重力改為各段斜率、無重力項），檢查 J 是否隨寫法改變；
    「無重力項」的 J 偏差約 −K_g/ω²（K_g = 重力力矩對角度的斜率；UP 時 K_g < 0，J 偏高），只用來看重力的影響。
    跨條件：J 對 1/A 回歸（J = J∞ + k/A）；B_local 對 ω² 回歸（電流相對編碼器延遲 Δ 時斜率 = J·Δ）。
    控制器模型（CSV 有 target_moment、target_qdd 欄位時）：見 _fit_target_moment。
    """
    with open(csv_path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    def col(key):
        if key not in rows[0]:
            return np.full(len(rows), np.nan)
        return np.array([float(r[key]) if r.get(key) not in (None, "", "None") else np.nan for r in rows])

    s = float(direction)
    t = np.array([float(r["timestamp"]) for r in rows])
    q = np.array([float(r[f"actual_q_{joint_index}"]) for r in rows])
    tq = s * np.array([float(r[f"target_qd_{joint_index}"]) for r in rows])
    tau = s * np.array([float(r[f"actual_current_{joint_index}"]) for r in rows]) * kt_out
    temp = col(f"joint_temp_{joint_index}")
    tm, tqdd = s * col(f"target_moment_{joint_index}"), s * col(f"target_qdd_{joint_index}")

    segs, skipped = find_modulation_segments(t, tq, v_cruise, conditions, dt, skip_s, trim_s)
    if not segs:
        print("[警告] 沒有找到調變區段。")
        return dict(segments=[], skipped=skipped, conditions={}, model={})

    for sg in segs:
        ii = sg["idx"]
        v, a, v_ph, a1, res = _fit_kinematics(t[ii], s * q[ii], sg["freq"])
        c_t, _ = _fit_sine(t[ii], tq[ii], sg["freq"], 0.5 * (t[ii[0]] + t[ii[-1]]))
        t_ph = c_t[1] - 1j * c_t[2]                               # 目標速度相量
        h = v_ph / t_ph
        sg.update(v=v, a=a, a_amp=a1, q_fit_rms=res, track_gain=abs(h),
                  track_lag_ms=-np.angle(h) / (2 * math.pi * sg["freq"]) * 1000.0,
                  temp=float(np.nanmean(temp[ii])) if np.any(np.isfinite(temp[ii])) else float("nan"))

    rip_all = _ripple_names(k_ripple)
    rip_main = _ripple_names(k_ripple, only=[k for k in (2, 4, 5, 10, 12) if k <= k_ripple])
    grav = ["gs", "gc"]
    res_c = {}
    for ci, (f, amp) in enumerate(conditions):
        cs = [sg for sg in segs if sg["cond"] == ci]
        if len(cs) < 2:
            continue
        seg_n = [f"seg{g}" for g in range(len(cs))]
        trv_n = [f"tr{g}" for g in range(len(cs))]
        cols_all = ["J", "B", "C"] + rip_all + seg_n + grav + trv_n
        Xs, ys = [], []
        for g, sg in enumerate(cs):
            ii = sg["idx"]
            phi = gear_ratio * q[ii]
            C = {"J": sg["a"], "B": sg["v"], "C": sg["v"] ** 2, "gs": np.sin(q[ii]), "gc": np.cos(q[ii])}
            for k in range(1, k_ripple + 1):
                C[f"c{k}"], C[f"s{k}"] = np.cos(k * phi), np.sin(k * phi)
            one, trv, zero = np.ones(len(ii)), s * (q[ii] - q[ii[0]]), np.zeros(len(ii))
            for h in range(len(cs)):
                C[f"seg{h}"] = one if h == g else zero
                C[f"tr{h}"] = trv if h == g else zero
            Xs.append(np.column_stack([C[n] for n in cols_all]))
            ys.append(tau[ii])
        XtX = sum(X.T @ X for X in Xs)
        Xty = sum(X.T @ y for X, y in zip(Xs, ys))
        pos = {n: i for i, n in enumerate(cols_all)}
        full = ["J", "B", "C"] + rip_all + seg_n + grav
        variants = {
            "完整": full,
            "無漣波項": ["J", "B", "C"] + seg_n + grav,
            "漣波只取 2、4、5、10、12 次": ["J", "B", "C"] + rip_main + seg_n + grav,
            "無 v² 項": ["J", "B"] + rip_all + seg_n + grav,
            "重力改為各段斜率": ["J", "B", "C"] + rip_all + seg_n + trv_n,
            "無重力項（只看影響）": ["J", "B", "C"] + rip_all + seg_n,
        }
        lag = int(round(hac_s / dt))

        def fit(names):
            si = [pos[n] for n in names]
            pp = _solve_normal(XtX, Xty, si)
            ee = [y - X[:, si] @ pp for X, y in zip(Xs, ys)]
            return pp, ee, _hac_cov([X[:, si] for X in Xs], ee, XtX[np.ix_(si, si)], lag)

        v_bar = float(np.mean(np.concatenate([sg["v"] for sg in cs])))
        p, es, cov = fit(full)
        J, B_loc = p[0], p[1] + 2 * p[2] * v_bar
        e = np.concatenate(es)
        J_var = {}
        for k, names in variants.items():
            pv, _, cv = (p, es, cov) if k == "完整" else fit(names)
            J_var[k] = (float(pv[0]), float(np.sqrt(cv[0, 0])))
        res_c[ci] = dict(
            freq=f, amp=amp, n_seg=len(cs), J=float(J), se_J=float(np.sqrt(cov[0, 0])),
            B_local=float(B_loc), v_bar=v_bar,
            se_B_local=float(np.sqrt(cov[1, 1] + 4 * v_bar ** 2 * cov[2, 2] + 4 * v_bar * cov[1, 2])),
            G_s=float(p[full.index("gs")]),
            G_c=float(p[full.index("gc")]),
            a_amp=float(np.mean([sg["a_amp"] for sg in cs])),
            freq_meas=float(np.mean([sg["freq"] for sg in cs])),
            track_gain=float(np.median([sg["track_gain"] for sg in cs])),
            track_lag_ms=float(np.median([sg["track_lag_ms"] for sg in cs])),
            temp=float(np.nanmean([sg["temp"] for sg in cs])) if any(np.isfinite(sg["temp"]) for sg in cs) else float("nan"),
            resid_rms=float(np.sqrt(np.mean(e ** 2))),
            J_variants={k: v[0] for k, v in J_var.items()}, se_J_variants={k: v[1] for k, v in J_var.items()})
        res_c[ci]["J_spread"] = float(np.ptp([v for k, v in res_c[ci]["J_variants"].items()
                                              if k != "無重力項（只看影響）"]))

    model = {}
    for ci in sorted({sg["cond"] for sg in segs}):
        mr = _fit_target_moment([sg for sg in segs if sg["cond"] == ci], tm, tqdd, tq, q)
        if mr["J_model"] is not None:
            model[ci] = mr
    out = dict(segments=segs, skipped=skipped, conditions=res_c, model=model)
    if model:
        out["J_model_mean"] = float(np.mean([mr["J_model"] for mr in model.values()]))

    def print_model():
        if not model:
            return
        print("控制器模型：target_moment = J_model·target_qdd + B_model·target_qd + 重力 + 各段常數（運動方向，目標值無量測雜訊）")
        for ci, mr in model.items():
            ratio = (f"；J ÷ J_model = {res_c[ci]['J'] / mr['J_model']:.3f}"
                     if ci in res_c and abs(mr["J_model"]) > 1e-9 else "")
            print(f"  條件 {ci + 1}：J_model = {mr['J_model']:.4f}，B_model = {mr['B_model']:.4f}，"
                  f"殘差 RMS {mr['model_resid_rms']:.4f} N·m（{mr['model_n']} 點）{ratio}")

    used = sorted(res_c)
    print(f"調變區段：{len(segs)} 段（無法配對 {skipped} 段）；每段去掉開頭 {skip_s * 1000:.0f} ms、"
          f"結尾 {trim_s * 1000:.0f} ms；角度擬合殘差中位數 {np.median([sg['q_fit_rms'] for sg in segs]):.2e} rad")
    if not used:
        print("[提示] 每個條件至少要 2 段才做回歸：QUICK、MID 只用來確認動作，J 請用 FULL 的資料。各段：")
        for g, sg in enumerate(segs):
            print(f"  第 {g + 1} 段：條件 {sg['cond'] + 1}，f = {sg['freq']:.3f} Hz，A = {sg['amp']:.4f} rad/s，"
                  f"{sg['n_cycles']:.2f} 個週期，實測加速度振幅 {sg['a_amp']:.3f} rad/s²，"
                  f"追隨增益 {sg['track_gain']:.3f}，延遲 {sg['track_lag_ms']:.2f} ms")
        print_model()
        return out
    print(f"{'條件':>4}{'f[Hz]':>7}{'A':>7}{'段數':>5}{'實測a振幅':>10}{'J':>9}{'±':>7}{'B_local':>9}{'±':>7}"
          f"{'追隨增益':>9}{'延遲ms':>8}{'溫度':>7}")
    for ci in used:
        r = res_c[ci]
        print(f"{ci + 1:4d}{r['freq_meas']:7.3f}{r['amp']:7.3f}{r['n_seg']:5d}{r['a_amp']:10.3f}{r['J']:9.4f}"
              f"{r['se_J']:7.4f}{r['B_local']:9.3f}{r['se_B_local']:7.3f}{r['track_gain']:9.3f}"
              f"{r['track_lag_ms']:8.2f}{r['temp']:7.2f}")
    print("J 隨模型寫法（各條件，J ± 標準差；最大差不含「無重力項」）：")
    for ci in used:
        r = res_c[ci]
        print(f"  條件 {ci + 1}：" + "，".join(f"{k} {v:.4f}±{r['se_J_variants'][k]:.4f}"
                                            for k, v in r["J_variants"].items())
              + f"；最大差 {r['J_spread']:.4f}")
    print_model()
    if len(used) >= 2:
        Jc = np.array([res_c[c]["J"] for c in used]); sJ = np.array([res_c[c]["se_J"] for c in used])
        p_m, s_m = _wls(np.ones((len(used), 1)), Jc, sJ)
        out["J_mean"], out["se_J_mean"] = float(p_m[0]), float(s_m[0])
        chi2 = float(np.sum(((Jc - p_m[0]) / sJ) ** 2))
        out["J_chi2"], out["J_dof"] = chi2, len(used) - 1
        print(f"J（各條件加權平均）= {p_m[0]:.4f} ± {s_m[0]:.4f}；各條件與平均差的卡方 = {chi2:.1f}"
              f"（自由度 {len(used) - 1}，遠大於自由度表示各條件的 J 不一致）")
        A = np.array([res_c[c]["a_amp"] for c in used])
        if np.ptp(A) > 0.1 * np.max(A):
            p_a, s_a = _wls(np.column_stack([np.ones(len(used)), 1.0 / A]), Jc, sJ)
            out.update(J_inf=float(p_a[0]), se_J_inf=float(s_a[0]), k_invA=float(p_a[1]), se_k_invA=float(s_a[1]))
            print(f"J 對 1/A 回歸：J∞ = {p_a[0]:.4f} ± {s_a[0]:.4f}，k = {p_a[1]:+.4f} ± {s_a[1]:.4f} N·m"
                  f"（k ≈ 0：J 不隨振幅變化）")
        wv = np.array([2 * math.pi * res_c[c]["freq_meas"] for c in used])
        if np.ptp(wv) > 0.1 * np.max(wv):
            Bc = np.array([res_c[c]["B_local"] for c in used]); sB = np.array([res_c[c]["se_B_local"] for c in used])
            p_b, s_b = _wls(np.column_stack([np.ones(len(used)), wv ** 2]), Bc, sB)
            out.update(B_slope_w2=float(p_b[1]), se_B_slope_w2=float(s_b[1]),
                       delay_ms=float(p_b[1] / p_m[0] * 1000), se_delay_ms=float(s_b[1] / p_m[0] * 1000))
            print(f"B_local 對 ω² 回歸：斜率 {p_b[1]:+.5f} ± {s_b[1]:.5f}；若全部來自電流相對編碼器的延遲，"
                  f"延遲 = {out['delay_ms']:+.2f} ± {out['se_delay_ms']:.2f} ms（也可能來自摩擦的動態特性）")
    return out


def gravity_compensated_csv(csv_path, payload_kg, k_axis=K_AXIS):
    """
    把名目模型的重力（沿實際六軸角度）從電流扣掉，另存 *_gcomp.csv（電流欄 = 電流 − g_j(q)/K_j）。
    六軸同時動時，第 j 軸的重力隨所有軸改變；單軸回歸的重力項（sin、cos q_j）只描述自己的角度，
    調變造成的角度振盪會把 ∂g/∂q 的誤差帶進 J（偏差約 −∂g/∂q/ω²，低頻最大）。扣掉名目重力後只剩模型誤差。
    """
    import csv as _csv
    out_path = os.path.splitext(csv_path)[0] + "_gcomp.csv"
    with open(csv_path, encoding="utf-8") as fi, open(out_path, "w", newline="", encoding="utf-8") as fo:
        rd = _csv.DictReader(fi)
        wr = _csv.DictWriter(fo, fieldnames=rd.fieldnames)
        wr.writeheader()
        for r in rd:
            q = [float(r[f"actual_q_{j}"]) for j in range(6)]
            gq = gravity_torque(q, payload_kg)
            for j in range(6):
                r[f"actual_current_{j}"] = float(r[f"actual_current_{j}"]) - gq[j] / k_axis[j]
            wr.writerow(r)
    return out_path


def analyze_velmod(csv_path, k_axis=K_AXIS, joints=range(6), variant="完整", payload_kg=None):
    """
    每軸：自己的條件（頻率 = 基準 + 偏移）、自己的巡航速度，正反轉各跑一次單軸速度調變回歸。
    payload_kg 不為 None 時先扣掉名目重力（gravity_compensated_csv）。
    """
    if payload_kg is not None:
        csv_path = gravity_compensated_csv(csv_path, payload_kg, k_axis)
    out = {}
    for j in joints:
        conds = joint_conditions(j)
        s = k_axis[j] / KT_OUT
        per = {}
        for d, tag in ((+1, "pos"), (-1, "neg")):
            r = _quiet(analyze_j3_velocity_modulation, csv_path, j, KT_OUT, d, conds, V_CRUISE[j])
            for ci, c in r["conditions"].items():
                J = c["J_variants"].get(variant, c["J"])
                per.setdefault(ci, {})[tag] = dict(J=J * s, se=c["se_J"] * s, B=c["B_local"] * s,
                                                   n_seg=c["n_seg"], gain=c["track_gain"],
                                                   Jm=r["model"].get(ci, {}).get("J_model"))
        out[j] = dict(conds=conds, per=per, K_used=k_axis[j])
    return out
