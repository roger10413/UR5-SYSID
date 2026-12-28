"""
UR5 六軸定速 MID 連跑 N 輪（Tc 跳動加測）—— 開頭確認一次，之後自動一輪接一輪
================================================================

用途：J1、J2 的 Tc 偶爾會突然變一階。把同一個 MID（0.02、0.05、0.12 rad/s 去回各一段）連續重複 N_RUNS 輪，
看三個速度是不是一起跳、跳多少。

這支不自己定義軌跡：規劃、安全檢查、URScript 全部用 ur5_six_axis_ident.py（MODE = CONSTVEL、MID），
每一輪送出的動作和手動跑一次 ident MID 完全相同。連跑的方式和 ur5_six_axis_warmup.py 相同（每一輪各送一次程式，
跑完、檢查過才送下一輪）。

和手動跑 12 次的差別：SIX、負載質量、周圍淨空只在開頭確認一次。補上的自動檢查（任何一項不過就停，不送下一輪）：
  送出前（每一輪都做）：六軸姿態 ±0.5°、第一次 movej 距離、教導器速度滑桿 100%
  跑完後（每一輪都做）：動作正常結束、時間不短於預估的 90%、滑桿全程 100%、六軸溫度都讀得到而且低於上限（沿用暖機的 50 °C）

★★★ 使用前必讀 ★★★
1. 執行中人要留在旁邊、手放在緊急停止附近：中間不會再停下來等人確認。
2. 要停就按一次 Ctrl+C（送 stopj 並結束全部）或緊急停止。不要用教導器的 Stop：兩輪之間按了擋不住下一輪。
3. 中斷後要重跑，先用 ur5_goto_pose.py SIX 回姿態。
4. 每一輪存成一個資料夾（名稱格式和 ident MID 相同），全部放在同一個 six_repeat_mid_<時間> 裡。

分析在本機跑：python analysis/analyze_run.py <某一輪的資料夾>
"""

import math
import os
import sys
import time
from datetime import datetime

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ur5_six_axis_ident as six      # noqa: E402  規劃、安全檢查、URScript
import ur5_six_axis_warmup as wu      # noqa: E402  每輪的溫度檢查

vm = six.vm
rtde_receive = six.rtde_receive


# ============================================================
# 使用者設定
# ============================================================

ROBOT_IP = "192.168.50.114"   # 執行前請再次確認（第二台 UR5 要改這裡和 PAYLOAD_KG）
N_RUNS = 2                    # 連跑幾輪：第一次用先跑 2 輪確認流程，沒問題再改 12
MIN_TIME_FRACTION = 0.9       # 一輪實際時間不到預估的這個比例就當成沒跑完（保護性停止、教導器按 Stop），不送下一輪
N_RUNS_LIMIT = 15             # N_RUNS 的上限（打錯成 120 手臂會連跑幾小時）：超過拒絕執行

MODE = "CONSTVEL"
STAGE = "MID"
POSE = "SIX"
PAYLOAD_KG = 1.30             # 教導器負載須相同，執行時還要再輸入一次；設 None 一律中止

OUTPUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")


def n_runs_problem(n_runs, limit=N_RUNS_LIMIT):
    """輪數必須是 1～limit 的整數；不合格回傳說明，合格回傳 None。預設拒絕。"""
    if isinstance(n_runs, bool) or not isinstance(n_runs, int) or not 1 <= n_runs <= limit:
        return f"N_RUNS = {n_runs!r} 要是 1～{limit} 的整數"
    return None


def temperature_problem(csv_path):
    """一輪跑完後的溫度檢查：任一軸讀不到或達上限就回傳說明，正常回傳 None。預設拒絕：檔案讀不了也算有問題。"""
    if wu.TEMP_ABORT_C is None or wu.TEMP_MIN_VALID_C is None:
        return "TEMP_ABORT_C 或 TEMP_MIN_VALID_C 未設定"
    try:
        _, t_max, bad, n = wu.block_temperatures(csv_path)
    except Exception as e:                             # noqa: BLE001  讀不到就不送下一輪
        return f"溫度檔讀不到：{e}"
    res = dict(T_max=t_max, T_invalid=bad)
    if n == 0:
        return "沒有任何溫度資料"
    blind = wu.temperature_unreadable(res)
    if blind:
        return "讀不到溫度：" + "、".join(f"J{j}" for j in blind)
    hot = wu.temperature_abort(res, wu.TEMP_ABORT_C)
    if hot:
        return "溫度達上限：" + "、".join(f"J{j} {t_max[j]:.1f} °C" for j in hot)
    return None


def write_summary(out_dir, status, held, logger):
    """和 ident 的 summary.txt 同格式。"""
    lines = [f"MODE: {MODE}", f"TEST_STAGE: {STAGE}", f"結束狀態: {status}",
             f"速度滑桿全程 100%: {'是' if held else '否（資料作廢）'}", logger.summary()]
    with open(os.path.join(out_dir, "summary.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def run_once(k, root, segs, pose_q):
    """
    跑一輪。回傳 None = 正常，可以跑下一輪；字串 = 停止原因。
    動作送出後，除了正常結束以外的任何情況（逾時、沒有動、Ctrl+C、例外）都送 stopj。
    """
    tag = f"six_{MODE.lower()}_{POSE.lower()}_{vm.payload_tag(PAYLOAD_KG)}_{STAGE.lower()}_{datetime.now():%Y%m%d_%H%M%S}"
    out_dir = os.path.join(root, tag)
    os.makedirs(out_dir)                               # 同名就報錯，不覆蓋
    csv_path = os.path.join(out_dir, tag + ".csv")
    logger = vm.RtdeLogger(ROBOT_IP, six.SAMPLE_HZ, csv_path, 0)
    status, sent = "未送出", False
    try:
        logger.start()
        if not logger.started_ok.wait(timeout=10.0):
            return f"RTDE 沒有資料：{logger.error}"
        q_now = [math.degrees(x) for x in logger.last_q_full]
        p_ok, p_lines = vm.check_pose(logger.last_q_full, POSE, six.POSES, six.POSE_TOL_DEG)
        checks = [(p_ok, "\n".join(p_lines)), six.check_start_position(q_now, segs[0]["start_deg"]),
                  vm.check_speed_fraction(logger.last_speed_fraction)]
        failed = [msg for good, msg in checks if not good]
        if k == 0:
            print("\n".join(msg for _, msg in checks))
        if failed:
            return "送出前檢查未通過：\n" + "\n".join(failed)
        script = six.build_urscript(segs, MODE, end_deg=pose_q)
        with open(os.path.join(out_dir, "program.script"), "w", encoding="utf-8") as fh:
            fh.write(script)
        planned = six.estimate_total_time(segs, q_now, MODE, pose_q)
        sent = True
        vm.send_urscript(ROBOT_IP, script)
        status, elapsed, _ = vm.wait_for_motion_complete(logger, planned)
        if status == "done" and not elapsed >= MIN_TIME_FRACTION * planned:
            status = "提早停止"                         # wait 只看 J0 靜止 1 秒，中途被停下來也會回 done
        if status != "done":
            vm.send_abort(ROBOT_IP)
            return f"動作沒有正常結束（{status}，{elapsed:.1f} s，預估 {planned:.1f} s）"
    except BaseException as e:
        if sent:
            vm.send_abort(ROBOT_IP)
        status = "使用者中斷" if isinstance(e, KeyboardInterrupt) else f"例外：{e}"
        raise
    finally:
        time.sleep(0.3)
        logger.stop()
        held = logger.speed_fraction_held()
        write_summary(out_dir, status, held, logger)
    if not held:
        return "執行中教導器速度滑桿低於 100% 或讀不到（這一輪作廢）"
    return temperature_problem(csv_path)


def main():
    print("=" * 70)
    print(f" UR5 六軸定速 {STAGE} 連跑 {N_RUNS} 輪（Tc 跳動加測）")
    print("=" * 70)
    bad = n_runs_problem(N_RUNS)
    if bad:
        print(f"[FAIL] {bad}，拒絕執行"); return
    pose_q = list(six.POSES[POSE]["q_deg"])
    segs = six.plan_constvel(six.stage_config(MODE, STAGE), pose_q)
    t_run = six.estimate_total_time(segs, pose_q, MODE, pose_q)
    print(f"每輪 {len(segs)} 段，預估 {t_run / 60:.1f} 分鐘；{N_RUNS} 輪動作共約 {N_RUNS * t_run / 60:.0f} 分鐘")

    ok, report, (lo, hi) = six.safety_check(segs, MODE, pose_q)
    print("\n".join(report))
    p_ok, p_msg = vm.check_payload_setting(PAYLOAD_KG)
    print(p_msg + ("  [OK]" if p_ok else "  [FAIL]"))
    if not (ok and p_ok):
        print("\n[中止] 安全檢查未通過。"); return
    if ROBOT_IP is None or rtde_receive is None:
        print("\n[中止] ROBOT_IP 未設定或找不到 rtde_receive，僅完成離線設計檢查。"); return

    print(f"\n[注意] 六軸須先擺到 {pose_q}°（可用 ur5_goto_pose.py SIX）；六軸會同時在下列範圍內移動：")
    for j in range(6):
        print(f"   J{j}: {lo[j]:.1f}° ～ {hi[j]:.1f}°")
    print(f"       ★ 確認後會自動連跑 {N_RUNS} 輪，中間不會再問。人要留在旁邊，手放在緊急停止附近。")
    if input(f"已確認周圍淨空、線材不會被拉扯，輸入 {POSE} 繼續：").strip() != POSE:
        print("已取消。"); return
    e_ok, e_msg = vm.check_payload_entry(PAYLOAD_KG, input("輸入教導器上的負載質量 [kg]："))
    print(e_msg)
    if not e_ok:
        print("[中止]"); return

    root = os.path.join(OUTPUT_DIR, f"six_repeat_{STAGE.lower()}_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(root)
    print("開始；Ctrl+C 中止（會送 stopj，後面的輪次也不跑）。")
    n_ok, result = 0, "未完成"
    try:
        for k in range(N_RUNS):
            why = run_once(k, root, segs, pose_q)
            if why is not None:
                vm.send_abort(ROBOT_IP)                # 控制器上的程式可能還在跑或只是暫停；重複送 stopj 無害
                result = f"停止（第 {k + 1} 輪：{why}）"; break
            n_ok += 1
            print(f"[{datetime.now():%H:%M:%S}] 第 {k + 1}/{N_RUNS} 輪完成")
        else:
            result = f"完成 {N_RUNS} 輪"
    except KeyboardInterrupt:
        vm.send_abort(ROBOT_IP)
        result = "中止（Ctrl+C）"
    except BaseException as e:
        vm.send_abort(ROBOT_IP)
        result = f"中止（例外：{e}）"
        raise
    finally:
        with open(os.path.join(root, "repeat_summary.txt"), "w", encoding="utf-8") as fh:
            fh.write(f"結果: {result}\n正常完成: {n_ok}/{N_RUNS} 輪\n")
        print(f"\n[結果] {result}；正常完成 {n_ok}/{N_RUNS} 輪")
        print(f"[存檔] {root}")


if __name__ == "__main__":
    main()
