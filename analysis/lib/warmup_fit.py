"""
暖機：B 的溫度換算（B30）與當天溫度係數擬合
================================================================

compensate 是 B30 的定義：暖機程式每批的停止判斷與健康指標都用這一份。
fit_temp_coef、temp_coef_report 原本在暖機程式結束時印出；現在只在分析端跑（analysis/analyze_run.py）。

★ 這個資料夾（analysis/lib/）只放離線分析：不連線、不送指令。上機程式（robot/）只在跑的當下需要時 import：
  - ur5_six_axis_warmup.py：每批的定速回歸（constvel_fit.analyze_constvel）與 B30 換算（warmup_fit.compensate）
  - ur5_pick_place_ident.py：跑完的動作檢查（pick_place_fit.trim_approach、run_check）
  改這幾個函式會改到上機時的判斷：要跑 tests/，3080 也要 git pull。其他函式只有分析端用。
  本資料夾不得 import robot/ 的程式；和上機程式重複的常數由 tests/test_analysis_lib.py 逐一比對。
"""

import math

import numpy as np


# 溫度換算：B30 = B / (1 + k·(T − T_REF_C))，T 是該批該軸的平均溫度。
# k 來自 11/30 一小時的 B 對溫度擬合（analysis/1130/warmup_drift_1130.py）：J0 −3.3±0.3、J1 −4.3±1.1、J2 −4.1±0.7、
# J5 −1.6±0.7 %/°C；用 11/26 獨立檢查，J0 原始差 19% → 換算後 4%。J3、J4 沒有可靠的值，填 0（不換算）。
T_REF_C = 30.0
B_TEMP_COEF = (-0.033, -0.043, -0.041, 0.0, 0.0, -0.016)
K_CHECK_TOL = 0.01            # 當天重新擬合的 k 和上面差超過 1 %/°C → 提醒換算可能不可靠
CONVERGE_JOINTS = (0, 1, 2)   # 暖機的判定軸（= ur5_six_axis_warmup.CONVERGE_JOINTS）


def compensate(B, T, coef=B_TEMP_COEF, t_ref=T_REF_C):
    """
    六軸 B 換算到 t_ref：B30 = B / (1 + k·(T − t_ref))。
    k = 0（J3、J4 沒有可靠的係數）原樣回傳。k ≠ 0 但溫度讀不到，回傳 NaN：預設拒絕，
    判定軸會變成「B 缺資料」，不會拿沒換算的 B 當 B30 判定完成。
    分母 ≤ 0.1 也回傳 NaN（J1 約 51 °C 以上才會發生；現在 TEMP_ABORT_C = 50 會先停，是給日後調高上限時的保護）。
    """
    out = []
    for b, t, k in zip(B, T, coef):
        if not k:
            out.append(b)
        elif not math.isfinite(t):
            out.append(float("nan"))
        else:
            d = 1.0 + k * (t - t_ref)
            out.append(b / d if d > 0.1 else float("nan"))
    return out


def fit_temp_coef(history, j, min_span_c=0.5):
    """用暖機各批的 B、T 擬合當天的 k [1/°C]（加權直線，斜率／平均 B）。溫度範圍 < min_span_c 回傳 None。"""
    pts = [(h["T"][j], h["B"][j], h.get("sd_B", [1.0] * 6)[j]) for h in history]
    pts = [p for p in pts if all(math.isfinite(x) for x in p) and p[2] > 0]
    if len(pts) < 3:
        return None
    t, b, s = (np.array(x) for x in zip(*pts))
    if t.max() - t.min() < min_span_c:
        return None
    s = np.maximum(s, 0.002 * np.abs(b))          # sd 下限 0.2%：不完整的批 sd 可能 ~1e-13，權重會壓掉其他批、矩陣奇異
    w = 1.0 / s ** 2
    X = np.column_stack([np.ones(len(t)), t])
    A = X.T @ (X * w[:, None])
    try:
        c = np.linalg.solve(A, X.T @ (w * b))
        var = float(np.linalg.inv(A)[1, 1])
    except np.linalg.LinAlgError:
        return None
    if not (math.isfinite(var) and var > 0):
        return None
    return float(c[1] / b.mean()), float(math.sqrt(var) / b.mean())


def temp_coef_report(history, joints=CONVERGE_JOINTS, coef=B_TEMP_COEF, tol=K_CHECK_TOL):
    """當天暖機資料擬合的 k 和程式裡的 B_TEMP_COEF 比；回傳 (文字行, 每軸結果 dict)。"""
    lines, out = [], {}
    for j in joints:
        f = fit_temp_coef(history, j)
        if f is None:
            lines.append(f"   J{j}: 溫度變化不到 0.5 °C 或批數不足，無法擬合"); continue
        k, sd = f
        diff = k - coef[j]
        if abs(diff) <= tol:
            flag, ok = "OK", True
        elif abs(diff) <= 2 * sd:                 # 暖機只升約 1 °C，誤差常比門檻大：差異在 2σ 內不下結論
            flag, ok = "差異在誤差內，暖機資料不夠判斷（等量測資料再擬合）", None
        else:
            flag, ok = "差太多，換算可能不可靠，比較時只用前後夾", False
        lines.append(f"   J{j}: 當天 {100 * k:+.1f} ± {100 * sd:.1f} %/°C，程式 {100 * coef[j]:+.1f} %/°C → {flag}")
        out[j] = dict(k=k, sd=sd, ok=ok)
    return lines, out
