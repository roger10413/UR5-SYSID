"""
暖機：停止判定（看溫度）、B 的溫度換算（B30）與當天溫度係數擬合
================================================================

temperature_settled 是暖機完成的判定（12/14 起看溫度，見下面「暖機停止條件」）；compensate 是 B30 的定義
（暖機每批照算照存、健康指標也用這一份）。fit_temp_coef、temp_coef_report 只在分析端跑（analysis/analyze_run.py）。

★ 這個資料夾（analysis/lib/）只放離線分析：不連線、不送指令。上機程式（robot/）只在跑的當下需要時 import：
  - ur5_six_axis_warmup.py：每批的定速回歸（constvel_fit.analyze_constvel）、B30 換算（warmup_fit.compensate）、
    暖機完成判定（warmup_fit.temperature_settled、temp_rates）與 B30 變化紀錄（warmup_fit.b30_spread）
  - ur5_pick_place_ident.py：跑完的動作檢查（pick_place_fit.trim_approach、run_check）
  改這幾個函式會改到上機時的判斷：要跑 tests/，3080 也要 git pull。其他函式只有分析端用。
  本資料夾不得 import robot/ 的程式；和上機程式重複的常數由 tests/test_analysis_lib.py 逐一比對。
"""

import math

import numpy as np

NAN = float("nan")

# 溫度換算：B30 = B / (1 + k·(T − T_REF_C))，T 是該批該軸的平均溫度。
# k 來自 11/30 一小時的 B 對溫度擬合（analysis/1130/warmup_drift_1130.py）：J0 −3.3±0.3、J1 −4.3±1.1、J2 −4.1±0.7、
# J5 −1.6±0.7 %/°C；用 11/26 獨立檢查，J0 原始差 19% → 換算後 4%。J3、J4 沒有可靠的值，填 0（不換算）。
# 12/10 下午同一場次擬合出來 J0 只有 −1.2 %/°C：暖機中 k 不穩，所以 12/14 起 B30 只記錄、不拿來判定暖機完成。
T_REF_C = 30.0
B_TEMP_COEF = (-0.033, -0.043, -0.041, 0.0, 0.0, -0.016)
K_CHECK_TOL = 0.01            # 當天重新擬合的 k 和上面差超過 1 %/°C → 提醒換算可能不可靠
CONVERGE_JOINTS = (0, 1, 2)   # 暖機的判定軸（= ur5_six_axis_warmup.CONVERGE_JOINTS）

# ============================================================
# 暖機停止條件（12/14 起）：看溫度，不看 B
# ============================================================
# 11/26 版看原始 B、11/30 版看 B30（最近 3 批差多少），兩版都太早停：每批 B 的雜訊（1～2%）比每批的漂移（0.5～1%）大，
# 7 分鐘看不出 B 還在漂；B30 用的 k 在暖機中也不穩。12/10 下午冷機開始，第 4 批（9 分鐘）就判定完成：J0 28.0 °C，
# 熱平衡約 30.6 °C（下午的溫度時間常數 J0～J2 約 22～26 分、手腕 25～29 分，analysis/1210/warmup_thermal_1210.py）。
# 溫度讀值雖以 0.01 °C 為單位，但真機約變 0.1 °C 才更新一次（低溫升時平台可達 6～7 分）；
# 仍比每批 B 的雜訊（1～2%）穩得多：最近 RATE_BLOCKS 批的溫升速率夠小，就是接近熱平衡
# （溫度照指數接近平衡時，離平衡的距離 = 速率 × 時間常數；τ ≈ 25 分、速率 0.3 °C/10 分 → 約 0.75 °C）。
# 熱機開始時前幾批溫升慢或停在感測器平台上（12/10 上午第 1～2 批 J1 停在 31.09，第 3 批 J0～J2 速率 0.24、0.05、0.28，第 4 批 J0、J2 才升到 0.44、0.49），所以至少 6 批（約 14 分）。
# 下面幾個是分析端重播用的預設值，必須和上機程式的設定相同（tests/test_analysis_lib.py 比對）。
WARM_MIN_BLOCKS = 6           # = ur5_six_axis_warmup.MIN_BLOCKS
RATE_BLOCKS = 3               # = ur5_six_axis_warmup.N_RATE_BLOCKS
RATE_MAX = 0.3                # [°C/10 分] = ur5_six_axis_warmup.TEMP_RATE_MAX
WARM_MIN_SEG = 20             # = 2 × len(ur5_six_axis_warmup.BLOCK_SPEEDS)：每批每軸應有的定速段數


def _f(x):
    """轉成 float；None、空白、不是數字 → NaN。"""
    try:
        return float(x)
    except (TypeError, ValueError):
        return NAN


def temp_rates(history, n_blocks=RATE_BLOCKS):
    """
    六軸溫升速率 [°C/10 分]：最近 n_blocks 批的平均溫度 T 對批結束時刻 t_min [分] 直線回歸的斜率 × 10。
    每批動作、長度都相同，用結束時刻或中點算斜率一樣（只差一個固定的位移）。
    批數不足、任一批的時刻或該軸溫度不是有限值、時刻沒有拉開 → 該軸 NaN（預設拒絕：判定時當成缺資料）。
    """
    out = [NAN] * 6
    if n_blocks < 2 or len(history) < n_blocks:
        return out
    rows = history[-n_blocks:]
    t = np.array([_f(h.get("t_min")) for h in rows])
    if not np.all(np.isfinite(t)) or t.max() - t.min() < 1e-6 or np.any(np.diff(t) <= 0):
        return out
    tc = t - t.mean()
    for j in range(6):
        T = np.array([_f((h.get("T") or [NAN] * 6)[j]) for h in rows])
        if np.all(np.isfinite(T)):
            out[j] = float(10.0 * (tc @ (T - T.mean())) / (tc @ tc))
    return out


def temperature_settled(history, min_blocks=WARM_MIN_BLOCKS, n_blocks=RATE_BLOCKS, rate_max=RATE_MAX,
                        joints=CONVERGE_JOINTS, min_seg=WARM_MIN_SEG):
    """
    暖機完成判定（12/14 起）。history：每批一筆 dict（t_min、T，最好有 n_seg）。回傳 (是否完成, 說明, 六軸溫升速率)。
    完成 = 以下都成立：
      1. 至少 max(min_blocks, n_blocks) 批；
      2. 判定軸在最近 n_blocks 批裡每一批都完整（定速段數 ≥ min_seg）：沒照計畫動的批不發熱，溫度會變平，
         不能當成熱平衡（例如中途保護性停止、J0 靜止被當成跑完）；
      3. 判定軸最近 n_blocks 批的 |溫升速率| < rate_max [°C/10 分]。降溫也算還沒平衡
         （例如剛跑完較重的實驗，開始時比暖機動作的平衡溫度還熱）。
    溫度或時刻缺值（速率 NaN）、門檻不是正數、沒有判定軸 → 未完成（預設拒絕）。手腕（J3～J5）的速率照算、不判定。
    沒有 n_seg 的紀錄（舊資料）不做第 2 項檢查；上機程式每批都會存 n_seg。
    """
    rates = temp_rates(history, n_blocks)
    need = max(min_blocks, n_blocks)
    if len(history) < need:
        return False, f"未滿最少批數 {need}", rates
    if not (isinstance(rate_max, (int, float)) and not isinstance(rate_max, bool) and math.isfinite(rate_max)
            and rate_max > 0):
        return False, f"溫升速率門檻 {rate_max!r} 不是正數", rates
    if not joints:
        return False, "沒有判定軸", rates
    def _seg_ok(h, j):
        if "n_seg" not in h:
            return True
        ns = h["n_seg"]
        if not isinstance(ns, (list, tuple)) or j >= len(ns):
            return False
        v = _f(ns[j])
        return math.isfinite(v) and v >= min_seg

    short = [f"J{j}" for j in joints if any(not _seg_ok(h, j) for h in history[-n_blocks:])]
    if short:
        return False, f"批不完整（定速段數 < {min_seg}，可能中途停止）：" + "、".join(short), rates
    missing = [f"J{j}" for j in joints if not math.isfinite(rates[j])]
    if missing:
        return False, "溫度缺資料：" + "、".join(missing), rates
    moving = [f"J{j} {rates[j]:+.2f}" for j in joints if abs(rates[j]) >= rate_max]
    if moving:
        return False, f"溫度還在變（°C/10 分，須 < {rate_max:g}）：" + "、".join(moving), rates
    return True, (f"最近 {n_blocks} 批溫升都 < {rate_max:g} °C/10 分（"
                  + "、".join(f"J{j} {rates[j]:+.2f}" for j in joints) + "）"), rates


def b30_spread(history, n_blocks=RATE_BLOCKS, coef=B_TEMP_COEF, t_ref=T_REF_C):
    """最近 n_blocks 批 B30 的（最大 − 最小）／平均，六軸；只記錄（12/14 起不判定）。批數不足或缺值 → NaN。"""
    out = [NAN] * 6
    if len(history) < n_blocks or n_blocks < 1:
        return out
    b30 = [h["B30"] if "B30" in h else compensate(h["B"], h["T"], coef, t_ref) for h in history[-n_blocks:]]
    for j in range(6):
        vals = [_f(b[j]) for b in b30]
        if all(math.isfinite(v) for v in vals) and np.mean(vals):
            out[j] = (max(vals) - min(vals)) / abs(float(np.mean(vals)))
    return out


# 11/30～12/10 的停止條件（看 B30）：12/14 起上機不用，留著重播舊資料（analysis/1126/six_warmup_offline_1126.py）。
# 最近 B30_N_BLOCKS 批 B30 的（最大 − 最小）／平均 < max(B30_STABLE_FRAC[j], B30_NOISE_K × sd_B／B)，放寬後上限 B30_LIMIT_CAP。
B30_N_BLOCKS = 3
B30_STABLE_FRAC = (0.03, 0.05, 0.05, 0.05, 0.05, 0.05)
B30_NOISE_K = 2.0
B30_LIMIT_CAP = 0.10


def b30_limits(history, n_stable=B30_N_BLOCKS, frac=B30_STABLE_FRAC, noise_k=B30_NOISE_K, cap=B30_LIMIT_CAP):
    """（舊規則）每軸門檻 = max(frac_j, noise_k × 最近 n_stable 批 sd_B／B 的中位數)，放寬後不超過 max(frac_j, cap)。"""
    lim = list(frac)
    for j in range(6):
        rel = [h["sd_B"][j] / abs(h["B"][j]) for h in history[-n_stable:]
               if "sd_B" in h and math.isfinite(h["sd_B"][j]) and math.isfinite(h["B"][j]) and h["B"][j]]
        if rel:
            lim[j] = min(max(frac[j], noise_k * float(np.median(rel))), max(frac[j], cap))
    return lim


B30_MIN_BLOCKS = 4            # 舊規則的最少批數


def b30_converged(history, min_blocks=B30_MIN_BLOCKS, n_stable=B30_N_BLOCKS, frac=B30_STABLE_FRAC, noise_k=B30_NOISE_K,
                  joints=CONVERGE_JOINTS, min_seg=WARM_MIN_SEG):
    """
    （舊規則，11/30～12/10 上機用的 is_converged，算式與預設值未改）回傳 (是否完成, 說明, 六軸 spread)。
    判定軸在最近 n_stable 批裡有一批定速段數 < min_seg 就當成缺資料。
    """
    spreads = b30_spread(history, n_stable) if len(history) >= n_stable else [NAN] * 6
    lim = b30_limits(history, n_stable, frac, noise_k)
    if len(history) < max(min_blocks, n_stable):
        return False, f"未滿最少批數 {max(min_blocks, n_stable)}", spreads
    short = [f"J{j}" for j in joints if any("n_seg" in h and h["n_seg"][j] < min_seg for h in history[-n_stable:])]
    if short:
        return False, f"批不完整（定速段數 < {min_seg}，可能中途停止）：" + "、".join(short), spreads
    missing = [f"J{j}" for j in joints if not math.isfinite(spreads[j])]
    if missing:
        return False, "B 缺資料：" + "、".join(missing), spreads
    bad = [f"J{j} {100 * spreads[j]:.1f}%≥{100 * lim[j]:.1f}%" for j in joints if spreads[j] >= lim[j]]
    if bad:
        return False, "B30 未穩定：" + "、".join(bad), spreads
    return True, (f"B30 最近 {n_stable} 批變化都在門檻內（"
                  + "、".join(f"J{j} {100 * spreads[j]:.1f}%<{100 * lim[j]:.1f}%" for j in joints) + "）"), spreads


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
