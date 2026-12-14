"""
UR5 六軸暖機（12/14 起：關節溫度不再上升才算完成）—— 暖機完成後接著跑 ur5_six_axis_ident.py
================================================================

暖機動作就是一小段六軸定速鑑別（和 ur5_six_axis_ident.py 的 CONSTVEL 同一個姿態、同一條路徑、同一個窗口）：
  每一批 = BLOCK_SPEEDS（0.05～0.20 rad/s 先升後降）× 去程、回程，約 2.3 分鐘。每批跑完、手臂停下後，
  算六軸的 B、Tc、B30 與平均溫度，再決定要不要送下一批。

★★★ 12/14 起（第三版）：停止條件改看溫度 ★★★
11/26 版看原始 B、11/30 版看換算到 30 °C 的 B30（最近 3 批差多少），兩版都太早停：
  - 每批 B 的雜訊（1～2%）比每批的漂移（0.5～1%）大，3 批（7 分鐘）看不出 B 還在漂；
  - B30 用固定的溫度係數 k，但暖機中每場的 k 都不一樣（J0：11/30 −3.3、12/10 下午 −1.2 %/°C），換算拉不平；
  - 用要量的東西來判斷可不可以開始量，本身是循環的。
  12/10 下午冷機開始，第 4 批（9 分鐘）就判定完成：J0 28.0 °C，熱平衡約 30.6 °C；溫度時間常數 J0～J2 約 22～26 分鐘，
  要 30～37 分鐘才進 1 °C 以內（手腕 55～73 分鐘）。上午看起來成功，只是因為開機後已經放了約一小時。
  到同一個熱狀態時 B 重現得很好：12/10 15:20 溫度和上午只差 0.2～0.4 °C，J0 的 B 26.29 vs 26.31。
  （11/26 曾看到 J1 溫度還在升、B 已不動，所以當時改看 B；之後 11/30、12/10 的資料顯示 B 的漂移跟著溫度走。
   等溫度平衡是保守的做法：溫度平衡時 B 也穩了，最多只是多等一點時間。）
所以現在：
  - 每批結束後算判定軸（J0～J2）最近 N_RATE_BLOCKS 批平均溫度的溫升速率；|速率| 都 < TEMP_RATE_MAX
    （0.3 °C/10 分，時間常數約 25 分時約離平衡 0.75 °C）才算暖機完成。
  - 至少 MIN_BLOCKS（6）批，約 14 分鐘：熱機開始時溫升先慢後快（感測器跟著馬達、減速機慢慢熱起來），
    而且溫度讀值約變 0.1 °C 才更新一次（溫升慢時平台可達 6～7 分鐘），短時間內算出的速率會跳：
    12/10 上午第 3 批三軸速率都 < 0.3（0.24、0.05、0.28；J1 前兩批讀值根本沒動），第 4 批 J0、J2 又升到 0.44、0.49。
    太早判定會停在還沒開始升溫、或剛好停在讀值平台上的時候。
  - 再跑一批會超過 MAX_MINUTES（90 分）就停（看實際經過的時間），結果標「達最長時間」（健康指標仍把之後的定速當成熱機）；
    這時如果還不到最少批數（max(MIN_BLOCKS, N_RATE_BLOCKS)，預設 6；MAX_MINUTES 設得太短、每批又比預估慢），
    結果標「停止（時間不足…）」，健康指標不當成熱機。
  - 預估（第三版還沒上機；12/10 兩場暖機都只跑了 4 批）：
    冷機開始約 45～60 分鐘 —— 12/10 下午的擬合曲線用同一套判定、整批平均溫度重播約 49 分鐘
    （analysis/1210/warmup_thermal_1210.py 第 3c 段）；
    先開機（放開剎車）約一小時再開始，大約 15～20 分鐘 —— 最少 6 批約 14 分鐘；12/10 上午的連續時間線重播在 18.7 分成立，
    但那時已在暖機後的六軸 FULL 上、又碰到讀值平台，只能粗估。
  - B、B30（換算到 30 °C）照算、照存，只記錄、不判定。手腕（J3～J5）溫度只記錄（Tc、τ02 的溫度係數小）。
  - 暖機動作只用 0.05～0.20，發熱和六軸 FULL（含 0.005～0.03 低速段）不完全一樣：暖機完成後接著跑 FULL，
    溫度可能還會小幅變化，FULL 的溫度照樣記錄。
  每批的定速回歸、B30 換算與暖機完成判定在 analysis/lib/（constvel_fit.analyze_constvel、warmup_fit.compensate、
  warmup_fit.temperature_settled），這支 import 使用。當天溫度係數擬合等分析在本機跑（analysis/analyze_run.py）；
  溫度時間線與重播：analysis/1210/warmup_thermal_1210.py。
  暖機批的 B 只用 0.05～0.20，比鑑別程式（0.005～0.20 九檔）低 2～10%（大軸）、15～28%（手腕），只和前後批比。

★★★ 使用前必讀 ★★★
1. 【12/14 改版，尚未上機】先用 TEST_STAGE = "QUICK"（只跑 1 批、不判定），確認動作、記錄與每批分析正常
   （溫升速率要 3 批才算得出來，QUICK 只有 1 批，速率欄顯示「—」是正常的），再跑 FULL。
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
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis", "lib"))
import ur5_six_axis_ident as six   # noqa: E402  規劃、安全檢查、URScript
import constvel_fit as cf          # noqa: E402  每批的定速回歸（和六軸 FULL、健康指標同一個）
# B30 換算、暖機完成判定、B30 變化紀錄（定義只在 warmup_fit）
from warmup_fit import B_TEMP_COEF, T_REF_C, b30_spread, compensate, temperature_settled   # noqa: E402

vm = six.vm
rtde_receive = six.rtde_receive


# ============================================================
# 使用者設定
# ============================================================

ROBOT_IP = "192.168.50.114"   # 執行前請再次確認（第二台 UR5 只改這裡）
# QUICK：只跑 1 批，不判定 —— 確認動作、記錄、每批分析
# FULL ：一批接一批，直到判定軸溫度穩定（暖機完成）或達 MAX_MINUTES
TEST_STAGE = "QUICK"

POSE = "SIX"
BLOCK_SPEEDS = [0.05, 0.08, 0.12, 0.16, 0.20, 0.20, 0.16, 0.12, 0.08, 0.05]   # rad/s，先升後降：批內的漂移在平均中抵銷

MIN_BLOCKS = 6                # 至少跑幾批（約 14 分鐘）：熱機開始時溫升先慢後快，要過了這段才判定（見檔頭）
MAX_MINUTES = 90.0            # 冷機開始預估 45～60 分鐘溫度才穩定；再跑一批會超過就停，結果標「達最長時間」
N_RATE_BLOCKS = 3             # 溫升速率用最近幾批的平均溫度回歸（3 批約 7 分鐘）
TEMP_RATE_MAX = 0.3           # [°C/10 分] 判定軸最近 N_RATE_BLOCKS 批的 |溫升速率| 都小於這個才算暖機完成；設 None 一律中止
TEMP_RATE_MAX_LIMIT = 1.0     # TEMP_RATE_MAX 的上限（打錯成 30 就等於沒有停止條件）：超過拒絕執行
MAX_MINUTES_LIMIT = 120.0     # MAX_MINUTES 的上限（打錯成 900 手臂會連續跑 15 小時）：超過拒絕執行
BLOCK_OVERHEAD_S = 3.0        # 每批除了動作以外的時間（RTDE 啟動、等靜止、分析）；12/10 實測每批約 139.9 s、動作預估 136.8 s
                              # 要是 ≥ 0 的數，否則拒絕執行
CONVERGE_JOINTS = (0, 1, 2)   # 判定軸（手腕 J3～J5 溫度只記錄：Tc、τ02 的溫度係數小，而且手腕要 55～73 分鐘才平衡）

# B30 = B / (1 + k·(T − T_REF_C))，T 是該批該軸的平均溫度：照算、照存，只記錄、不判定。
# T_REF_C、B_TEMP_COEF 與 compensate 在 analysis/lib/warmup_fit.py（健康指標用同一份），上面 import。

TEMP_ABORT_C = 50.0           # 任一軸溫度上限 [°C]：11/26 熱機後最高約 40 °C，再留 10 °C；只會讓暖機提早停，偏保守。設 None 一律中止
TEMP_MIN_VALID_C = 10.0       # 溫度讀值低於這個值當成讀不到（控制器讀不到時可能回傳 0）；真機最低 23.6 °C。設 None 一律中止

OUTPUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")


# ============================================================
# 每批分析與暖機完成判定（純函式，可離線測試）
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


def block_result(csv_path, speeds=BLOCK_SPEEDS, center_deg=None):
    """一批的六軸 B、Tc（constvel_fit.analyze_constvel，已乘 K_AXIS / KT_OUT）、溫度，與換算到 T_REF_C 的 B30。"""
    center_deg = six.POSES[POSE]["q_deg"] if center_deg is None else center_deg
    r = cf.analyze_constvel(csv_path, center_deg=center_deg, speeds=sorted(set(speeds)))
    nan = float("nan")
    T, Tmax, T_bad, n_rows = block_temperatures(csv_path)
    B = [r[j].get("B", nan) for j in range(6)]
    return dict(B=B, sd_B=[r[j].get("sd_B", nan) for j in range(6)], B30=compensate(B, T),
                Tc=[r[j].get("Tc", nan) for j in range(6)], n_seg=[r[j]["n_pos"] + r[j]["n_neg"] for j in range(6)],
                T=T, T_max=Tmax, T_invalid=T_bad, n_rows=n_rows)


def is_warm(history):
    """
    暖機完成判定（warmup_fit.temperature_settled，用這支的設定）。回傳 (是否完成, 說明, 六軸溫升速率 [°C/10 分])。
    判定軸最近 N_RATE_BLOCKS 批每一批都完整（定速段數 = 2 × BLOCK_SPEEDS 的檔數；沒照計畫動的批不發熱，
    溫度會變平）、溫度都讀得到，而且 |溫升速率| 都 < TEMP_RATE_MAX，至少 MIN_BLOCKS 批。缺資料一律未完成。
    """
    return temperature_settled(history, min_blocks=MIN_BLOCKS, n_blocks=N_RATE_BLOCKS, rate_max=TEMP_RATE_MAX,
                               joints=CONVERGE_JOINTS, min_seg=2 * len(BLOCK_SPEEDS))


def _is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def _is_pos_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) and x > 0


def stop_rule_problems():
    """
    停止條件的設定檢查（預設拒絕）：回傳問題清單（空 = 沒問題）。設定錯了暖機可能永遠判定不了完成（白跑到 MAX_MINUTES），
    或判定軸是空的、門檻太寬、批數夠就直接判定完成（等於沒有停止條件），或最長時間太長。
    最長時間內跑得了幾批要用每批的時間算，在 main() 檢查（max_blocks_within）。
    """
    bad = []
    if TEMP_RATE_MAX is None:
        bad.append("TEMP_RATE_MAX 尚未設定")
    elif not (_is_pos_num(TEMP_RATE_MAX) and TEMP_RATE_MAX <= TEMP_RATE_MAX_LIMIT):
        bad.append(f"TEMP_RATE_MAX = {TEMP_RATE_MAX!r} 要是 0～{TEMP_RATE_MAX_LIMIT:g} 的正數 [°C/10 分]")
    if not (_is_int(N_RATE_BLOCKS) and N_RATE_BLOCKS >= 2):
        bad.append(f"N_RATE_BLOCKS = {N_RATE_BLOCKS!r} 要是 ≥ 2 的整數")
    if not (_is_int(MIN_BLOCKS) and MIN_BLOCKS >= 1):
        bad.append(f"MIN_BLOCKS = {MIN_BLOCKS!r} 要是 ≥ 1 的整數")
    if not (_is_pos_num(MAX_MINUTES) and MAX_MINUTES <= MAX_MINUTES_LIMIT):
        bad.append(f"MAX_MINUTES = {MAX_MINUTES!r} 要是 0～{MAX_MINUTES_LIMIT:g} 的正數")
    if not (isinstance(BLOCK_OVERHEAD_S, (int, float)) and not isinstance(BLOCK_OVERHEAD_S, bool)
            and math.isfinite(BLOCK_OVERHEAD_S) and BLOCK_OVERHEAD_S >= 0):
        bad.append(f"BLOCK_OVERHEAD_S = {BLOCK_OVERHEAD_S!r} 要是 ≥ 0 的數 [s]")
    if not (isinstance(CONVERGE_JOINTS, (tuple, list)) and len(CONVERGE_JOINTS) > 0
            and all(_is_int(j) and 0 <= j <= 5 for j in CONVERGE_JOINTS)):
        bad.append(f"CONVERGE_JOINTS = {CONVERGE_JOINTS!r} 要是 0～5 的軸號，至少一軸")
    return bad


def max_blocks_within(max_minutes, t_block_s, overhead_s=None):
    """
    max_minutes 內最多跑幾批：每批實際約 t_block_s + overhead_s 秒，第 k 批結束時「再跑一批會超過」就不送，
    所以 = 1 + floor((max_minutes·60 − t_block_s) / (t_block_s + overhead_s))，至少 1。overhead_s 預設是 BLOCK_OVERHEAD_S（呼叫時才讀）。
    跑的時候另外用實際經過的時間檢查（main）：每批都比預估慢時也不會超過；只有最後一批突然比前一批慢
    （例如 RTDE 啟動慢）時，可能稍微超過。
    """
    if overhead_s is None:
        overhead_s = BLOCK_OVERHEAD_S
    return max(1, 1 + int(math.floor((max_minutes * 60.0 - t_block_s) / (t_block_s + overhead_s))))


def time_limit_result(n_blocks):
    """
    達最長時間時的結果。健康指標把「達最長時間」開頭的結果當成熱機（health_index.WARM_OK），
    所以還不到最少批數（MAX_MINUTES 設得太短、每批又比預估慢）時不標「達最長時間」。
    最少批數和 main() 開始前的檢查一樣用 max(MIN_BLOCKS, N_RATE_BLOCKS)（預設 6）。
    """
    n_min = max(MIN_BLOCKS, N_RATE_BLOCKS)
    if n_blocks < n_min:
        return f"停止（時間不足：只跑了 {n_blocks} 批，未達最少 {n_min} 批）"
    return f"達最長時間 {MAX_MINUTES:.0f} 分鐘，溫度未穩定"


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


def fmt_rate(r):
    return f"{r:+5.2f}" if math.isfinite(r) else f"{'—':>5}"


def format_row(k, el, res, why):
    return (f"{k:3d}{el:7.1f} | " + " ".join(f"{b:6.2f}" for b in res["B"]) + " | "
            + " ".join(f"{b:6.2f}" for b in res["B30"]) + " | "
            + " ".join(f"{t:4.1f}" for t in res["T"]) + " | "
            + " ".join(fmt_rate(r) for r in res.get("rate", [float("nan")] * 6)) + f" | {why}")


# ============================================================
# 主流程
# ============================================================

def main():
    print("=" * 70)
    print(f" UR5 六軸暖機（溫度穩定）：TEST_STAGE = {TEST_STAGE}")
    print("=" * 70)
    if TEST_STAGE not in ("QUICK", "FULL"):
        print(f"[中止] 未知的 TEST_STAGE {TEST_STAGE!r}"); return
    rule_bad = stop_rule_problems()
    if rule_bad:                                   # 設定錯了就不算 max_blocks、不連線（MAX_MINUTES 可能不是數字）
        print("[FAIL] 停止條件設定有誤，拒絕執行：" + "；".join(rule_bad)); return
    pose_q = list(six.POSES[POSE]["q_deg"])
    segs = six.plan_constvel(BLOCK_SPEEDS, pose_q)
    t_block = six.estimate_total_time(segs, pose_q, "CONSTVEL", pose_q)
    max_blocks = 1 if TEST_STAGE == "QUICK" else max_blocks_within(MAX_MINUTES, t_block)
    if TEST_STAGE == "FULL" and max_blocks < max(MIN_BLOCKS, N_RATE_BLOCKS):
        print(f"[FAIL] MAX_MINUTES = {MAX_MINUTES:g} 分鐘（最多 {max_blocks} 批）小於最少判定批數 "
              f"{max(MIN_BLOCKS, N_RATE_BLOCKS)}，拒絕執行"); return
    if TEST_STAGE == "QUICK":
        print(f"每批 {len(segs)} 段（速度 {BLOCK_SPEEDS}），預估 {t_block / 60:.1f} 分鐘；QUICK 只跑 1 批（不判定停止）")
    else:
        print(f"每批 {len(segs)} 段（速度 {BLOCK_SPEEDS}），預估 {t_block / 60:.1f} 分鐘；"
              f"最長 {MAX_MINUTES:.0f} 分鐘（最多 {max_blocks} 批，再跑一批會超過就停）")
        print(f"停止：至少 {MIN_BLOCKS} 批，且 " + "、".join(f"J{j}" for j in CONVERGE_JOINTS)
              + f" 最近 {N_RATE_BLOCKS} 批平均溫度的 |溫升速率| 都 < {TEMP_RATE_MAX:g} °C/10 分"
              + f"（手腕溫度、B、B30 只記錄；冷機開始預估 45～60 分鐘）")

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
          + " ".join(f"{'T' + str(j):>4}" for j in range(6)) + " | "
          + " ".join(f"{'dT' + str(j):>5}" for j in range(6)) + " | 判定（dT = 溫升 °C/10 分）")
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
                t0 = time.monotonic()
            vm.send_urscript(ROBOT_IP, script)
            status, _, _ = vm.wait_for_motion_complete(logger, six.estimate_total_time(segs, q_now, "CONSTVEL", pose_q))
            time.sleep(0.3)
            logger.stop(); logger = None
            if status != "done":
                vm.send_abort(ROBOT_IP)
                result = f"中止（第 {b + 1} 批 {status}）"; break
            res = block_result(csv_path)
            el = (time.monotonic() - t0) / 60.0
            res.update(block=b + 1, t_min=el)
            history.append(res)
            warm, why, rates = is_warm(history)
            res["rate"] = rates                              # 判定軸 + 手腕的溫升速率（存檔用）
            res["spread"] = b30_spread(history, N_RATE_BLOCKS)   # B30 最近幾批的變化：只記錄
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
            if TEST_STAGE == "FULL":                   # 看實際經過的時間：再跑一批會超過 MAX_MINUTES 就不送
                dur = el - (history[-2]["t_min"] if len(history) > 1 else 0.0)
                if el + max(dur, t_block / 60.0) > MAX_MINUTES:
                    result = time_limit_result(len(history)); break
        else:
            result = "QUICK 完成" if TEST_STAGE == "QUICK" else time_limit_result(len(history))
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
        with open(os.path.join(out_dir, "warmup_history.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(result=result, stop_rule="temperature", block_speeds=BLOCK_SPEEDS,
                           n_rate_blocks=N_RATE_BLOCKS, temp_rate_max=TEMP_RATE_MAX, min_seg=2 * len(BLOCK_SPEEDS),
                           converge_joints=CONVERGE_JOINTS, min_blocks=MIN_BLOCKS, max_minutes=MAX_MINUTES,
                           t_ref_c=T_REF_C, b_temp_coef=B_TEMP_COEF, temp_abort_c=TEMP_ABORT_C,
                           temp_min_valid_c=TEMP_MIN_VALID_C, history=history),
                      fh, ensure_ascii=False, indent=1)
        with open(os.path.join(out_dir, "summary.txt"), "w", encoding="utf-8") as fh:
            fh.write(f"模式: {TEST_STAGE}\n結果: {result}\n")
            fh.write("批,分鐘," + ",".join(f"B{j}" for j in range(6)) + "," + ",".join(f"B30_{j}" for j in range(6))
                     + "," + ",".join(f"T{j}" for j in range(6)) + "," + ",".join(f"dT{j}" for j in range(6))
                     + "  （dT = 最近幾批的溫升速率 °C/10 分）\n")
            for h in history:
                fh.write(f"{h['block']},{h['t_min']:.2f}," + ",".join(f"{x:.4f}" for x in h["B"]) + ","
                         + ",".join(f"{x:.4f}" for x in h["B30"]) + "," + ",".join(f"{x:.2f}" for x in h["T"]) + ","
                         + ",".join(f"{x:.3f}" for x in h.get("rate", [float("nan")] * 6)) + "\n")

    print(f"\n[結果] {result}")
    print(f"[存檔] {out_dir}")
    print("當天溫度係數擬合等分析在本機跑：python analysis/analyze_run.py <這個資料夾>")
    if result.startswith("停止（讀不到溫度"):
        print("溫度讀不到時溫度上限沒有作用，所以停止。請看最後一批 CSV 的 joint_temp_* 欄（空白或接近 0 = 控制器沒有回傳溫度），"
              "查明原因前不要再跑暖機。")
    if result == "暖機完成":
        print("接著請直接執行 ur5_six_axis_ident.py（MODE = CONSTVEL、TEST_STAGE = FULL），避免間隔過久又變冷。")
    if result.startswith("達最長時間"):
        print(f"{MAX_MINUTES:.0f} 分鐘內溫度沒有穩定（室溫在變？）：手臂已經熱了，仍可接著跑 ur5_six_axis_ident.py；"
              "請記下室溫與開機時間。")
    if result.startswith("停止（時間不足"):
        print(f"MAX_MINUTES（{MAX_MINUTES:g} 分鐘）內跑不到 {max(MIN_BLOCKS, N_RATE_BLOCKS)} 批（每批比預估慢）：這次不算暖機完成，"
              "請加大 MAX_MINUTES 再跑。")


if __name__ == "__main__":
    main()
