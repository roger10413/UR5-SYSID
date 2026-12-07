"""
UR5 六軸暖機（以「換算到 30 °C 的 B」穩定當停止條件）—— 暖機完成後接著跑 ur5_six_axis_ident.py
================================================================

★★★ 11/30 起改版：不再等原始 B 收斂 ★★★
11/30 舊版判定 5 批（11.7 分鐘）完成，但之後一小時 J0 的 B 又降 6%，溫度也一直升（約 3.4 °C/h）；
指數擬合 J0 τ ≈ 34 分鐘，要約 90 分鐘才進 1% 以內 —— 等原始 B 不變不可行。
B 的漂移幾乎都跟著關節溫度走（J0 −3.3、J1 −4.3、J2 −4.1 %/°C）；換算到 30 °C 後 J0 一小時只差 1.2%，
11/26（沒參與擬合）原始差 19% → 換算後 4%。所以現在：
  - 每批算 B30 = B / (1 + k·(T − 30))，停止條件看 B30（最近 3 批，J0 < 3%、J1/J2 < max(5%, 2·sd/B)，放寬後上限 10%，
    至少 4 批）。判定軸 B30 算不出來（溫度缺值）或那一批定速段數不足（中途停止）一律當成未完成；
    溫度讀不到則直接停止（見「使用前必讀」2）。
  - 量測結果一律附溫度與 B30；比較不同動作仍以「前後夾」為主，B30 是第二道檢查。
  - 結束時用當天暖機資料擬合 k，和 B_TEMP_COEF 差超過 1 %/°C 會提醒。
  分析與重播：analysis/1130/warmup_drift_1130.py；Notion「暖機重新規劃：用溫度換算取代等 B 收斂」。
以下「想法」「結束條件」是 11/26 版的背景，門檻已被上面取代。

★★★ 想法（11/26 版）★★★

11/26 六軸定速 4 輪：冷機第 1 輪的 B 比熱機高 8～19%，Tc 只差約 2%；而且 J1 溫度還在升時 B 已經不動，
所以「暖機完成」不能只看關節溫度，要看 B 本身有沒有停止變化。

這支程式的暖機動作就是一小段六軸定速鑑別（和 ur5_six_axis_ident.py 的 CONSTVEL 同一個姿態、同一條路徑、同一個窗口）：
  每一批 = BLOCK_SPEEDS（0.05～0.20 rad/s 先升後降）× 去程、回程，約 2 分鐘。
每批跑完、手臂停下後，用和鑑別程式相同的分析（analyze_constvel，正反合併）算出六軸的 B、Tc，
再決定要不要送下一批。暖機過程本身就是一條「B 隨時間、溫度變化」的紀錄（論文 4.2 溫度一節可用）。

結束條件（暖機完成）：
  1. 已暖機至少 MIN_MINUTES 分鐘，且
  2. 最近 N_STABLE_BLOCKS 批，CONVERGE_JOINTS（J0～J2）每一軸 B 的（最大 − 最小）／平均 < B_STABLE_FRAC
  未達成但累計超過 MAX_MINUTES 也結束（註明「未達穩定」）。結束時回到姿態 SIX，直接接著跑鑑別程式。
  手腕三軸（J3～J5）的 B 照樣每批算、印出、存檔，但不當停止條件。

門檻與判定軸的來源：11/26 四輪資料只取 0.05～0.20 的段落離線重算（analysis/1126/six_warmup_offline_1126.py）：
  - 冷機 → 熱機，暖機批的 B 降 16～21%（J0～J2）、11～31%（J3～J5）。
  - 熱機後三批之間的差異：J1 3.0%、J2 1.0%（J0 6.7%，但那是還在單調下降 27.4 → 25.9 → 25.6，不是雜訊）；
    手腕 J3 8%、J4 5%、J5 12%，半批之間 J5 甚至差到 25% —— 手腕 B 小、Tc 占大部分，2 分鐘一批估不準斜率，
    拿來當停止條件會一直判定未收斂。手腕在冷機第 1 輪後也已穩定（整輪 B 的變異 1.6～5%），和大軸同時變熱。
  - 暖機批只用 0.05～0.20，B 比鑑別程式（0.005～0.20 九檔）低 2～10%（大軸）、15～28%（手腕）（低速段斜率較大），
    所以暖機批的 B 只拿來和前後批比，不和鑑別結果比。

★★★ 使用前必讀 ★★★
1. 【新程式，尚未上機】先用 TEST_STAGE = "QUICK"（只跑 1 批、不判定），確認動作、記錄與每批分析正常。
   動作和 ur5_six_axis_ident.py CONSTVEL 完全相同（同一個 plan_constvel、build_urscript、安全檢查），只是速度檔不同。
2. 【溫度上限 TEMP_ABORT_C、TEMP_MIN_VALID_C 未設定一律中止】任一批結束時任一軸溫度 ≥ 上限就停止、回姿態。
   任一軸該批有任何一筆溫度讀不到、或低於 TEMP_MIN_VALID_C（10 °C，防止控制器讀不到時回傳 0），跑完該批也停止：
   溫度讀不到時溫度上限沒有作用，這樣最多只有 1 批（約 2.3 分鐘）沒有溫度保護。
   10/22～11/30 真機約 363 萬筆樣本沒有一筆讀不到或低於 10 °C，最低 23.6 °C（11/26 冷機）。
3. 【六軸視窗、法蘭高度等】沿用 ur5_six_axis_ident.py 的設定與 safety_check。
4. 【姿態】程式不會擺姿態：先用 ur5_goto_pose.py SIX；連上 RTDE 後以實際角度檢查六軸（±0.5°）。
5. 【教導器速度滑桿】每批送出前檢查，不是 100% 或讀不到就停止。
6. 【Ctrl+C】會送 stopj；最可靠的仍是緊急停止按鈕。
"""

import csv
import json
import math
import os
import sys
import time
from datetime import datetime

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ur5_six_axis_ident as six   # noqa: E402  規劃、安全檢查、URScript、定速分析

vm = six.vm
rtde_receive = six.rtde_receive


# ============================================================
# 使用者設定
# ============================================================

ROBOT_IP = "192.168.50.114"   # 執行前請再次確認（第二台 UR5 只改這裡）
# QUICK：只跑 1 批，不判定收斂 —— 確認動作、記錄、每批分析
# FULL ：一批接一批，直到六軸 B 收斂或達 MAX_MINUTES
TEST_STAGE = "QUICK"

POSE = "SIX"
BLOCK_SPEEDS = [0.05, 0.08, 0.12, 0.16, 0.20, 0.20, 0.16, 0.12, 0.08, 0.05]   # rad/s，先升後降：批內的漂移在平均中抵銷

MIN_BLOCKS = 4                # 至少跑幾批（約 9 分鐘）：避開冷機暫態（11/30 第 1 批 J2 換算後仍偏高）
MAX_MINUTES = 30.0
N_STABLE_BLOCKS = 3
CONVERGE_JOINTS = (0, 1, 2)   # 當停止條件的軸（手腕 B 每批估計雜訊 5～12%，只記錄）
# 停止門檻：最近 N_STABLE_BLOCKS 批 B30 的（最大 − 最小）／平均 < max(B_STABLE_FRAC[j], NOISE_K × sd_B／B)
B_STABLE_FRAC = (0.03, 0.05, 0.05, 0.05, 0.05, 0.05)   # J1、J2 每批雜訊較大（11/30 暖機批 sd 2～3%），3% 太嚴
NOISE_K = 2.0
LIMIT_CAP = 0.10              # 雜訊放寬後的門檻上限（11/30 實際門檻 3%、5～6%、5%，碰不到）

# 溫度換算：B30 = B / (1 + k·(T − T_REF_C))，T 是該批該軸的平均溫度。
# k 來自 11/30 一小時的 B 對溫度擬合（analysis/1130/warmup_drift_1130.py）：J0 −3.3±0.3、J1 −4.3±1.1、J2 −4.1±0.7、
# J5 −1.6±0.7 %/°C；用 11/26 獨立檢查，J0 原始差 19% → 換算後 4%。J3、J4 沒有可靠的值，填 0（不換算）。
T_REF_C = 30.0
B_TEMP_COEF = (-0.033, -0.043, -0.041, 0.0, 0.0, -0.016)
K_CHECK_TOL = 0.01            # 當天重新擬合的 k 和上面差超過 1 %/°C → 提醒換算可能不可靠

TEMP_ABORT_C = 50.0           # 任一軸溫度上限 [°C]：11/26 熱機後最高約 40 °C，再留 10 °C；只會讓暖機提早停，偏保守。設 None 一律中止
TEMP_MIN_VALID_C = 10.0       # 溫度讀值低於這個值當成讀不到（控制器讀不到時可能回傳 0）；真機最低 23.6 °C。設 None 一律中止

OUTPUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")


# ============================================================
# 每批分析與收斂判定（純函式，可離線測試）
# ============================================================

def block_temperatures(csv_path, min_valid_c=TEMP_MIN_VALID_C):
    """
    每軸溫度：有效樣本（有限且 ≥ min_valid_c）的平均與最大值、每軸無效樣本數（讀不到或低於 min_valid_c）、總列數。
    無效樣本不算進平均與最大值：控制器回傳的 0 不能把平均溫度拉低（B30 會跟著偏）。
    """
    sums, cnt, mx, bad, n = np.zeros(6), np.zeros(6), np.full(6, -np.inf), [0] * 6, 0
    with open(csv_path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            n += 1
            for j in range(6):
                try:
                    v = float(r.get(f"joint_temp_{j}"))
                except (TypeError, ValueError):       # 空白、None、沒有這一欄
                    v = float("nan")
                if not (math.isfinite(v) and v >= min_valid_c):
                    bad[j] += 1; continue
                sums[j] += v; cnt[j] += 1; mx[j] = max(mx[j], v)
    mean = [float(s / c) if c else float("nan") for s, c in zip(sums, cnt)]
    return mean, [float(m) if math.isfinite(m) else float("nan") for m in mx], bad, n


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


def block_result(csv_path, speeds=BLOCK_SPEEDS, center_deg=None):
    """一批的六軸 B、Tc（同 ur5_six_axis_ident.analyze_constvel，已乘 K_AXIS / KT_OUT）、溫度，與換算到 T_REF_C 的 B30。"""
    center_deg = six.POSES[POSE]["q_deg"] if center_deg is None else center_deg
    r = six.analyze_constvel(csv_path, center_deg=center_deg, speeds=sorted(set(speeds)))
    nan = float("nan")
    T, Tmax, T_bad, n_rows = block_temperatures(csv_path)
    B = [r[j].get("B", nan) for j in range(6)]
    return dict(B=B, sd_B=[r[j].get("sd_B", nan) for j in range(6)], B30=compensate(B, T),
                Tc=[r[j].get("Tc", nan) for j in range(6)], n_seg=[r[j]["n_pos"] + r[j]["n_neg"] for j in range(6)],
                T=T, T_max=Tmax, T_invalid=T_bad, n_rows=n_rows)


def stable_limits(history, n_stable=N_STABLE_BLOCKS, frac=B_STABLE_FRAC, noise_k=NOISE_K, cap=LIMIT_CAP):
    """
    每軸門檻 = max(frac_j, noise_k × 最近 n_stable 批 sd_B／B 的中位數)，但放寬後不超過 max(frac_j, cap)：
    某幾批雜訊特別大時，門檻不能放寬到幾乎一定判定完成。沒有 sd_B 就只用 frac_j。
    """
    lim = list(frac)
    for j in range(6):
        rel = [h["sd_B"][j] / abs(h["B"][j]) for h in history[-n_stable:]
               if "sd_B" in h and math.isfinite(h["sd_B"][j]) and math.isfinite(h["B"][j]) and h["B"][j]]
        if rel:
            lim[j] = min(max(frac[j], noise_k * float(np.median(rel))), max(frac[j], cap))
    return lim


def is_converged(history, min_blocks=MIN_BLOCKS, n_stable=N_STABLE_BLOCKS, frac=B_STABLE_FRAC, noise_k=NOISE_K,
                 joints=CONVERGE_JOINTS, min_seg=2 * len(BLOCK_SPEEDS)):
    """
    history：每批一筆 dict（B30 或 B＋T，最好有 sd_B、n_seg）。回傳 (是否完成, 說明, 六軸 spread)。
    spread_j = 最近 n_stable 批 B30_j 的（最大 − 最小）／平均；六軸都算，只有 joints 用來判定。
    用換算到 T_REF_C 的 B30，不用原始 B：原始 B 隨溫度一直降（11/30 一小時降 10%），等不到收斂（見檔頭）。
    判定軸在最近 n_stable 批裡有一批定速段數 < min_seg（例如中途保護性停止、J0 靜止被當成跑完），就當成缺資料。
    11/30 實機每批每軸都是 20 段（= 2 × BLOCK_SPEEDS 的 10 檔）。
    """
    def b30(h):
        return h["B30"] if "B30" in h else compensate(h["B"], h["T"])

    spreads = [float("nan")] * 6
    if len(history) >= n_stable:
        for j in range(6):
            vals = [b30(h)[j] for h in history[-n_stable:]]
            if all(math.isfinite(v) for v in vals):
                spreads[j] = (max(vals) - min(vals)) / abs(float(np.mean(vals)))
    lim = stable_limits(history, n_stable, frac, noise_k)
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


def temperature_abort(result, limit_c):
    """回傳超過上限的軸（空清單 = 沒有）。"""
    return [j for j in range(6) if math.isfinite(result["T_max"][j]) and result["T_max"][j] >= limit_c]


def temperature_unreadable(result):
    """
    回傳這一批溫度讀不到的軸（空清單 = 都讀得到）：該軸有任何一筆讀不到或低於 TEMP_MIN_VALID_C（T_invalid > 0），
    或整批沒有有效樣本（T_max 是 NaN）。temperature_abort 會跳過 NaN，沒有這一關的話，讀不到溫度時溫度上限沒有作用。
    預設拒絕：result 沒有 T_invalid 或 T_max 就當六軸都讀不到。
    """
    bad = result.get("T_invalid", [1] * 6)
    tmax = result.get("T_max", [float("nan")] * 6)
    return [j for j in range(6) if bad[j] > 0 or not math.isfinite(tmax[j])]


def format_row(k, el, res, why):
    return (f"{k:3d}{el:7.1f} | " + " ".join(f"{b:6.2f}" for b in res["B"]) + " | "
            + " ".join(f"{b:6.2f}" for b in res["B30"]) + " | "
            + " ".join(f"{t:4.1f}" for t in res["T"]) + f" | {why}")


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


# ============================================================
# 主流程
# ============================================================

def main():
    print("=" * 70)
    print(f" UR5 六軸暖機（B 收斂）：TEST_STAGE = {TEST_STAGE}")
    print("=" * 70)
    if TEST_STAGE not in ("QUICK", "FULL"):
        print(f"[中止] 未知的 TEST_STAGE {TEST_STAGE!r}"); return
    pose_q = list(six.POSES[POSE]["q_deg"])
    segs = six.plan_constvel(BLOCK_SPEEDS, pose_q)
    t_block = six.estimate_total_time(segs, pose_q, "CONSTVEL", pose_q)
    max_blocks = 1 if TEST_STAGE == "QUICK" else max(1, int(math.ceil(MAX_MINUTES * 60.0 / t_block)))
    print(f"每批 {len(segs)} 段（速度 {BLOCK_SPEEDS}），預估 {t_block / 60:.1f} 分鐘；最多 {max_blocks} 批")
    print(f"停止：至少 {MIN_BLOCKS} 批，且最近 {N_STABLE_BLOCKS} 批換算到 {T_REF_C:.0f} °C 的 B30 變化 < 門檻（"
          + "、".join(f"J{j} {100 * B_STABLE_FRAC[j]:.0f}%" for j in CONVERGE_JOINTS)
          + f"，雜訊大時放寬到 {NOISE_K:.0f}×sd/B、最多 {100 * LIMIT_CAP:.0f}%；手腕只記錄）")

    ok, report, (lo, hi) = six.safety_check(segs, "CONSTVEL", pose_q)
    print("\n".join(report))
    unset = [name for name, v in (("TEMP_ABORT_C", TEMP_ABORT_C), ("TEMP_MIN_VALID_C", TEMP_MIN_VALID_C)) if v is None]
    if unset:
        ok = False; print(f"[FAIL] {'、'.join(unset)} 尚未設定，拒絕執行")
    else:
        print(f"[OK] 溫度上限 {TEMP_ABORT_C:.1f} °C；任一軸有一筆溫度讀不到或低於 {TEMP_MIN_VALID_C:.0f} °C，該批跑完就停止")
    if not ok:
        print("\n[中止] 安全檢查未通過。"); return
    if ROBOT_IP is None or rtde_receive is None:
        print("\n[中止] ROBOT_IP 未設定或找不到 rtde_receive，僅完成離線設計檢查。"); return

    print(f"\n[注意] 六軸須先擺到 {pose_q}°（可用 ur5_goto_pose.py SIX）；六軸會同時在下列範圍內移動：")
    for j in range(6):
        print(f"   J{j}: {lo[j]:.1f}° ～ {hi[j]:.1f}°")
    if input(f"已確認周圍淨空、線材不會被拉扯，輸入 {POSE} 繼續：").strip() != POSE:
        print("已取消。"); return

    tag = f"six_warmup_{TEST_STAGE.lower()}_{datetime.now():%Y%m%d_%H%M%S}"
    out_dir = os.path.join(OUTPUT_DIR, tag)
    os.makedirs(out_dir, exist_ok=True)
    script = six.build_urscript(segs, "CONSTVEL", end_deg=pose_q)
    with open(os.path.join(out_dir, "program.script"), "w", encoding="utf-8") as fh:
        fh.write(script)

    history, result, t0, logger = [], "未完成", None, None
    print(f"\n{'批':>3}{'分鐘':>7} | " + " ".join(f"{'B' + str(j):>6}" for j in range(6)) + " | "
          + " ".join(f"{'B30_' + str(j):>6}" for j in range(6)) + " | "
          + " ".join(f"{'T' + str(j):>4}" for j in range(6)) + " | 判定")
    try:
        for b in range(max_blocks):
            csv_path = os.path.join(out_dir, f"block_{b + 1:02d}.csv")
            logger = vm.RtdeLogger(ROBOT_IP, six.SAMPLE_HZ, csv_path, 0)
            logger.start()
            if not logger.started_ok.wait(timeout=10.0):
                result = f"中止（RTDE 沒有資料：{logger.error}）"; break
            q_now = [math.degrees(x) for x in logger.last_q_full]
            checks = []
            if b == 0:
                p_ok, p_lines = vm.check_pose(logger.last_q_full, POSE, six.POSES, six.POSE_TOL_DEG)
                checks.append((p_ok, "\n".join(p_lines)))
            checks.append(six.check_start_position(q_now, segs[0]["start_deg"]))
            checks.append(vm.check_speed_fraction(logger.last_speed_fraction))
            failed = [msg for good, msg in checks if not good]
            if b == 0:
                print("\n".join(msg for _, msg in checks))
            if failed:
                print(f"\n[停止] 第 {b + 1} 批送出前檢查未通過：\n" + "\n".join(failed))
                result = "停止（送出前檢查未通過）"; break
            if t0 is None:
                t0 = time.time()
            vm.send_urscript(ROBOT_IP, script)
            status, _, _ = vm.wait_for_motion_complete(logger, six.estimate_total_time(segs, q_now, "CONSTVEL", pose_q))
            time.sleep(0.3)
            logger.stop(); logger = None
            if status != "done":
                vm.send_abort(ROBOT_IP)
                result = f"中止（第 {b + 1} 批 {status}）"; break
            res = block_result(csv_path)
            el = (time.time() - t0) / 60.0
            res.update(block=b + 1, t_min=el)
            history.append(res)
            warm, why, spreads = is_converged(history)
            res["spread"] = spreads
            res["limit"] = stable_limits(history)          # 這一批判定實際用的門檻（存檔用）
            print(format_row(b + 1, el, res, why))
            hot = temperature_abort(res, TEMP_ABORT_C)
            if hot:
                result = "停止（溫度達上限：" + "、".join(f"J{j} {res['T_max'][j]:.1f} °C" for j in hot) + "）"; break
            blind = temperature_unreadable(res)
            if blind:                                  # 溫度讀不到時溫度上限沒有作用：不送下一批
                result = ("停止（讀不到溫度：" + "、".join(f"J{j} 無效 {res['T_invalid'][j]}/{res['n_rows']} 筆" for j in blind)
                          + "）"); break
            if TEST_STAGE == "FULL" and warm:
                result = "暖機完成"; break
        else:
            result = "QUICK 完成" if TEST_STAGE == "QUICK" else f"達最長時間 {MAX_MINUTES:.0f} 分鐘，未達穩定"
    except KeyboardInterrupt:
        vm.send_abort(ROBOT_IP)
        result = "中止（Ctrl+C）"
        print("\n[中止] 使用者中斷。")
    except BaseException:
        vm.send_abort(ROBOT_IP)
        result = "中止（例外）"
        raise
    finally:
        if logger is not None:
            logger.stop()
        try:                                          # 擬合出錯不能擋住紀錄檔，也不能蓋掉 Ctrl+C 或原本的例外
            k_lines, k_fit = temp_coef_report(history)
        except Exception as e:                        # noqa: BLE001
            k_lines, k_fit = [f"   溫度係數擬合失敗：{e!r}"], {}
        with open(os.path.join(out_dir, "warmup_history.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(result=result, block_speeds=BLOCK_SPEEDS, b_stable_frac=B_STABLE_FRAC, noise_k=NOISE_K,
                           limit_cap=LIMIT_CAP, n_stable_blocks=N_STABLE_BLOCKS, min_seg=2 * len(BLOCK_SPEEDS),
                           converge_joints=CONVERGE_JOINTS, min_blocks=MIN_BLOCKS, max_minutes=MAX_MINUTES,
                           t_ref_c=T_REF_C, b_temp_coef=B_TEMP_COEF, temp_abort_c=TEMP_ABORT_C,
                           temp_min_valid_c=TEMP_MIN_VALID_C, temp_coef_fit=k_fit, history=history),
                      fh, ensure_ascii=False, indent=1)
        with open(os.path.join(out_dir, "summary.txt"), "w", encoding="utf-8") as fh:
            fh.write(f"模式: {TEST_STAGE}\n結果: {result}\n")
            fh.write("批,分鐘," + ",".join(f"B{j}" for j in range(6)) + "," + ",".join(f"B30_{j}" for j in range(6))
                     + "," + ",".join(f"T{j}" for j in range(6)) + "\n")
            for h in history:
                fh.write(f"{h['block']},{h['t_min']:.2f}," + ",".join(f"{x:.4f}" for x in h["B"]) + ","
                         + ",".join(f"{x:.4f}" for x in h["B30"]) + "," + ",".join(f"{x:.2f}" for x in h["T"]) + "\n")
            fh.write("當天暖機擬合的 B 溫度係數：\n" + "\n".join(k_lines) + "\n")

    print(f"\n[結果] {result}")
    print("[溫度係數] 暖機期間溫度只升約 1 °C，這個擬合很粗；完整檢查要加上之後量測的資料（analysis 端）：")
    print("\n".join(k_lines))
    print(f"[存檔] {out_dir}")
    if result.startswith("停止（讀不到溫度"):
        print("溫度讀不到時溫度上限沒有作用，所以停止。請看最後一批 CSV 的 joint_temp_* 欄（空白或接近 0 = 控制器沒有回傳溫度），"
              "查明原因前不要再跑暖機。")
    if result == "暖機完成":
        print("接著請直接執行 ur5_six_axis_ident.py（MODE = CONSTVEL、TEST_STAGE = FULL），避免間隔過久又變冷。")


if __name__ == "__main__":
    main()
