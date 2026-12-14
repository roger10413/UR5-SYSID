# -*- coding: utf-8 -*-
"""
六軸暖機（robot/ur5_six_axis_warmup.py）的離線測試。
執行：python -m unittest discover -s tests -v

1. 一批的規劃：和鑑別程式同一個 plan_constvel，安全檢查（使用者視窗）通過，約 2.3 分鐘。
2. 模擬一批（剛體模型 + 已知摩擦）：block_result 算回 B、Tc 誤差 < 1%，溫度欄平均正確。
3. 溫度換算 B30（只記錄）。
4. 停止判定（12/14 起看溫度，warmup_fit.temperature_settled）：最少批數、速率算式、門檻邊界、升溫／降溫都未完成、
   只看 J0～J2、溫度或時刻缺值、批不完整、門檻設定錯誤都當未完成；11/30、12/10 上午、12/10 下午實際暖機重播
   （舊規則都在第 4 批判定完成，新規則不會）；熱機開始溫升先慢後快（所以至少 6 批）；指數接近平衡的冷機
   （整批平均溫度，同上機）在 40～48 分判定；讀值約 0.1 °C 才更新一次（階梯）時判定仍在離平衡 1 °C 以內。
5. 舊規則（11/30～12/10 看 B30，warmup_fit.b30_converged）：留給 11/26 的分析重播，算式不變。
6. 當天溫度係數擬合（analysis/lib/warmup_fit；含 sd 極小時不丟例外）。
7. 溫度上限；溫度讀值檢查（空白、NaN、低於 TEMP_MIN_VALID_C 都算讀不到，不算進平均與最大值）。
8. main() 端對端（假的 RtdeLogger、假時鐘：每批 140 秒、不送指令、禁止網路）：溫度不變時第 MIN_BLOCKS 批判定完成並寫出紀錄；
   溫度先升後平時在第 8 批判定完成；溫度一直升時「再跑一批會超過 MAX_MINUTES」就停，結果以「達最長時間」開頭
   （健康指標認得），每批比預估慢時看實際經過的時間停、不超過 MAX_MINUTES；每批比預估快時跑滿最多批數（for-else）；
   還不到最少批數（max(MIN_BLOCKS, N_RATE_BLOCKS)）就碰到時間上限時結果標「停止（時間不足…）」，健康指標不當成熱機；
   Ctrl+C 仍送 stopj 並寫出紀錄；Ctrl+C 以外的例外（等待或每批分析出錯）也送 stopj、寫紀錄、logger 都 stop，例外照樣丟出；
   上機程式不再做溫度係數擬合；第 2 批滑桿 50% 不送出；動作逾時送 stopj；超過溫度上限停止；
   溫度整批讀不到、整批回傳 0、只有一筆是 0 都在第 1 批後停止（QUICK 也是）；前幾批正常、最後一批只有一筆溫度
   有問題時先停、不判定完成（檢查順序）；溫度設定或停止條件設定錯誤（含超過上限、最長時間內跑不到最少批數）時拒絕執行。
   每個 RtdeLogger 最後都要 stop。
"""

import os
import io
import sys
import copy
import json
import math
import shutil
import socket
import builtins
import tempfile
import threading
import unittest
import contextlib
from unittest import mock

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "robot"))
sys.path.insert(0, os.path.join(ROOT, "analysis", "six_axis"))

import ur5_six_axis_ident as six
import ur5_six_axis_warmup as wu
sys.path.insert(0, os.path.join(ROOT, "analysis", "lib"))
import warmup_fit as wf  # noqa: E402
sys.path.insert(0, os.path.join(ROOT, "analysis", "health"))
import health_index as hi  # noqa: E402
import sim_six_axis as sim

Q0 = list(six.POSES["SIX"]["q_deg"])
DT = 7.0 / 3.0                    # 每批約 2.33 分


def hist(*rows, T=30.0):
    """（舊規則用）溫度預設 30 °C（B30 = B），不給 sd_B → 門檻就是 B30_STABLE_FRAC。"""
    return [dict(B=list(r), T=[T] * 6) for r in rows]


def thist(*temps, dt=DT, n_seg=None):
    """暖機紀錄（只有時刻與溫度）：第 k 批在 dt·k 分結束；temps 每個元素是六軸溫度，或一個數字（六軸相同）。"""
    rows = []
    for k, t in enumerate(temps):
        r = dict(block=k + 1, t_min=dt * (k + 1), T=list(t) if isinstance(t, (list, tuple)) else [t] * 6)
        if n_seg is not None:
            r["n_seg"] = list(n_seg)
        rows.append(r)
    return rows


def flat(n, T=30.0):
    return thist(*([T] * n))


# 11/30 暖機 FULL 實際 5 批（warmup_history.json，程式自己的 0.05～0.20 速度範圍）
H1130 = [
    dict(B=[28.848, 21.860, 28.969, 2.947, 2.578, 3.805], sd_B=[0.320, 0.538, 0.317, 0.121, 0.090, 0.125],
         T=[27.38, 28.15, 29.04, 33.11, 33.57, 33.24], t_min=2.325),
    dict(B=[28.611, 20.966, 28.801, 2.848, 2.710, 3.832], sd_B=[0.336, 0.657, 0.457, 0.135, 0.061, 0.125],
         T=[27.56, 28.30, 29.22, 33.42, 34.04, 33.75], t_min=4.657),
    dict(B=[28.318, 21.136, 28.181, 2.886, 2.711, 3.828], sd_B=[0.314, 0.512, 0.309, 0.127, 0.098, 0.143],
         T=[27.77, 28.52, 29.41, 33.75, 34.47, 34.24], t_min=6.990),
    dict(B=[28.137, 21.188, 27.813, 2.769, 2.604, 3.929], sd_B=[0.313, 0.565, 0.212, 0.134, 0.100, 0.127],
         T=[27.98, 28.70, 29.58, 34.05, 34.89, 34.70], t_min=9.321),
    dict(B=[28.041, 20.949, 27.421, 2.844, 2.615, 3.925], sd_B=[0.255, 0.373, 0.520, 0.113, 0.092, 0.117],
         T=[28.20, 28.91, 29.76, 34.35, 35.30, 35.14], t_min=11.654),
]
for _h in H1130:
    _h["n_seg"] = [20] * 6

# 12/10 暖機 FULL 實際每批的結束時刻與平均溫度（上午：開機約一小時後；下午：午休關機後冷機開始）。兩次舊規則都在第 4 批判定完成。
H1210_AM = [dict(t_min=2.324, T=[30.34, 31.09, 31.48, 36.99, 38.72, 39.14]),
            dict(t_min=4.658, T=[30.36, 31.09, 31.49, 37.11, 38.91, 39.35]),
            dict(t_min=6.990, T=[30.45, 31.11, 31.61, 37.23, 39.09, 39.55]),
            dict(t_min=9.323, T=[30.57, 31.22, 31.72, 37.35, 39.27, 39.72])]
H1210_PM = [dict(t_min=2.326, T=[26.52, 26.91, 27.89, 28.94, 28.74, 27.78]),
            dict(t_min=4.658, T=[27.23, 27.45, 28.56, 30.38, 30.21, 29.55]),
            dict(t_min=6.990, T=[27.69, 27.96, 29.00, 31.34, 31.24, 30.72]),
            dict(t_min=9.322, T=[28.03, 28.32, 29.32, 32.01, 32.04, 31.64])]


class Plan(unittest.TestCase):
    def test_block_safe_and_short(self):
        segs = six.plan_constvel(wu.BLOCK_SPEEDS, Q0)
        self.assertEqual(len(segs), 2 * len(wu.BLOCK_SPEEDS))
        ok, lines, _ = six.safety_check(segs, "CONSTVEL", Q0)
        self.assertTrue(ok, "\n".join(lines))
        t = six.estimate_total_time(segs, Q0, "CONSTVEL", Q0)
        self.assertLess(t, 3 * 60)
        txt = six.build_urscript(segs, "CONSTVEL", end_deg=Q0)
        self.assertTrue(txt.isascii())


class SimBlock(unittest.TestCase):
    def test_recovers_friction(self):
        segs = six.plan_constvel(wu.BLOCK_SPEEDS, Q0)
        T, Q, QD, QDD = sim.trajectory(segs, "CONSTVEL", Q0)
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "block_01.csv")
            sim.write_csv(p, T, Q, QD, QDD, noise_a=0.0)
            r = wu.block_result(p)
        for j in range(6):
            self.assertAlmostEqual(r["B"][j] / sim.B_TRUE[j], 1.0, delta=0.01, msg=f"J{j} B")
            self.assertAlmostEqual(r["Tc"][j] / sim.TC_TRUE[j], 1.0, delta=0.01, msg=f"J{j} Tc")
            self.assertAlmostEqual(r["T"][j], 30.0)
            self.assertEqual(r["n_seg"][j], 2 * len(wu.BLOCK_SPEEDS))
        self.assertEqual(r["T_invalid"], [0] * 6)
        self.assertGreater(r["n_rows"], 0)
        self.assertEqual(wu.temperature_unreadable(r), [])


class Compensate(unittest.TestCase):
    def test_formula(self):
        b = wu.compensate([26.0, 19.0, 28.0, 2.8, 2.6, 3.5], [27.0, 30.0, 32.0, 35.0, 35.0, float("nan")])
        self.assertAlmostEqual(b[0], 26.0 / (1 - 0.033 * -3.0))
        self.assertAlmostEqual(b[1], 19.0)                       # 剛好 30 °C
        self.assertAlmostEqual(b[2], 28.0 / (1 - 0.041 * 2.0))
        self.assertAlmostEqual(b[3], 2.8)                        # k = 0 不換算
        self.assertTrue(math.isnan(b[5]))                        # k ≠ 0 但溫度缺值 → NaN（預設拒絕）
        b = wu.compensate([26.0, 19.0, 28.0, 2.8, 2.6, 3.5], [float("nan")] * 6)
        self.assertAlmostEqual(b[3], 2.8)                        # k = 0 的軸溫度缺值也照樣原值
        self.assertTrue(all(math.isnan(b[j]) for j in (0, 1, 2, 5)))

    def test_singular_denominator(self):
        b = wu.compensate([26.0] * 6, [60.0] * 6)                # J0 分母 0.01、J1/J2 已是負數 → NaN
        self.assertTrue(all(math.isnan(b[j]) for j in (0, 1, 2)))
        self.assertAlmostEqual(b[5], 26.0 / (1 - 0.016 * 30.0))  # J5 分母 0.52 仍正常換算
        b = wu.compensate([26.0] * 6, [wu.TEMP_ABORT_C] * 6)     # 溫度上限以內不會碰到保護
        self.assertTrue(all(math.isfinite(x) for x in b))

    def test_temperature_only_drift_is_flat(self):
        """B 完全照 k 隨溫度降：原始 B 一直降，B30 不變（b30_spread 是上機每批存的紀錄）。"""
        T = [27.0, 27.6, 28.2, 28.8, 29.4]
        rows = [dict(B=[26.0 * (1 + wu.B_TEMP_COEF[j] * (t - 30)) for j in range(6)], T=[t] * 6) for t in T]
        raw = (rows[-3]["B"][0] - rows[-1]["B"][0]) / rows[-1]["B"][0]
        self.assertGreater(raw, 0.03)                            # 原始 B 三批差 > 3%
        sp = wu.b30_spread(rows, wu.N_RATE_BLOCKS)
        self.assertLess(max(sp[:3]), 1e-9)
        self.assertTrue(wf.b30_converged(rows)[0])               # 舊規則（看 B30）會判定完成


class TempSettled(unittest.TestCase):
    """12/14 起的停止條件：J0～J2 最近 3 批的 |溫升速率| < 0.3 °C/10 分，至少 MIN_BLOCKS 批。"""
    N = wu.MIN_BLOCKS

    def test_settings(self):
        self.assertEqual((wu.MIN_BLOCKS, wu.N_RATE_BLOCKS, wu.TEMP_RATE_MAX, tuple(wu.CONVERGE_JOINTS)), (6, 3, 0.3, (0, 1, 2)))
        self.assertEqual(wu.MAX_MINUTES, 90.0)
        self.assertEqual((wu.TEMP_RATE_MAX_LIMIT, wu.MAX_MINUTES_LIMIT), (1.0, 120.0))
        self.assertEqual(wu.stop_rule_problems(), [])
        with mock.patch.object(wu, "TEMP_RATE_MAX", 1.0), mock.patch.object(wu, "MAX_MINUTES", 120.0):
            self.assertEqual(wu.stop_rule_problems(), [])                # 上限本身可以
        with mock.patch.object(wu, "BLOCK_OVERHEAD_S", 0):
            self.assertEqual(wu.stop_rule_problems(), [])                # 0 可以（只是最多批數算得比較多，跑的時候仍看實際時間）

    def test_max_blocks_within(self):
        """90 分鐘、每批動作 136.8 s + 3 s：第 k 批結束時再跑一批會超過就不送 → 38 批（最後一批約 88.5 分結束）。"""
        t_b = six.estimate_total_time(six.plan_constvel(wu.BLOCK_SPEEDS, Q0), Q0, "CONSTVEL", Q0)
        n = wu.max_blocks_within(90.0, t_b)
        self.assertEqual(n, 38)
        self.assertLessEqual(n * (t_b + wu.BLOCK_OVERHEAD_S) / 60.0, 90.0)
        self.assertGreater((n + 1) * (t_b + wu.BLOCK_OVERHEAD_S) / 60.0, 90.0)
        self.assertEqual(wu.max_blocks_within(13.0, t_b), 5)                # 13 分鐘跑不到 6 批（main 會拒絕）
        self.assertEqual(wu.max_blocks_within(1.0, t_b), 1)                 # 至少 1
        with mock.patch.object(wu, "BLOCK_OVERHEAD_S", 60.0):              # 預設值在呼叫時才讀 BLOCK_OVERHEAD_S
            self.assertEqual(wu.max_blocks_within(90.0, t_b), 27)

    def test_time_limit_result_boundary(self):
        """時間到時：剛好最少批數標「達最長時間」（健康指標算熱機），少一批標「時間不足」；最少批數和 main() 的事前檢查相同。"""
        n_min = max(wu.MIN_BLOCKS, wu.N_RATE_BLOCKS)
        self.assertTrue(wu.time_limit_result(n_min).startswith("達最長時間"))
        self.assertTrue(wu.time_limit_result(n_min).startswith(hi.WARM_OK))
        self.assertTrue(wu.time_limit_result(n_min - 1).startswith("停止（時間不足"))
        self.assertFalse(wu.time_limit_result(n_min - 1).startswith(hi.WARM_OK))
        with mock.patch.object(wu, "MIN_BLOCKS", 2):                      # MIN_BLOCKS < N_RATE_BLOCKS（3）時以 3 為準
            self.assertTrue(wu.time_limit_result(2).startswith("停止（時間不足"))
            self.assertTrue(wu.time_limit_result(3).startswith("達最長時間"))

    def test_min_blocks(self):
        ok, why, rates = wu.is_warm(flat(self.N - 1))
        self.assertFalse(ok); self.assertIn(f"未滿最少批數 {self.N}", why)
        self.assertEqual(rates[:3], [0.0] * 3)                   # 速率照算（3 批就有）
        ok, why, _ = wu.is_warm(flat(self.N))
        self.assertTrue(ok, why)

    def test_rate_formula(self):
        """3 批等間隔：速率 = (T3 − T1) / (2Δt) × 10 [°C/10 分]。"""
        h = thist(30.0, 30.1, 30.3)
        self.assertAlmostEqual(wf.temp_rates(h)[0], 0.3 / (2 * DT) * 10)
        self.assertTrue(all(math.isnan(x) for x in wf.temp_rates(h[:2])))      # 不到 3 批 → NaN
        self.assertAlmostEqual(wf.temp_rates(h, 2)[0], 0.2 / DT * 10)           # n_blocks = 2：最近 2 批
        self.assertTrue(all(math.isnan(x) for x in wf.temp_rates(h, 1)))        # 1 批算不出斜率

    def test_rising_not_warm(self):
        h = thist(*[30.0 + 0.1 * k for k in range(self.N)])      # 每批升 0.1 °C → +0.43 °C/10 分
        ok, why, rates = wu.is_warm(h)
        self.assertFalse(ok); self.assertIn("溫度還在變", why)
        for j in range(3):
            self.assertIn(f"J{j} +0.43", why)
        self.assertAlmostEqual(rates[0], 0.2 / (2 * DT) * 10)

    def test_threshold_edge(self):
        base = [30.0] * (self.N - 3)
        for r, want in ((0.299, True), (0.301, False)):
            d = r * 2 * DT / 10                                  # 最近 3 批頭尾溫差
            with self.subTest(rate=r):
                self.assertEqual(wu.is_warm(thist(*base, 30.0, 30.0 + d / 2, 30.0 + d))[0], want)

    def test_cooling_also_not_warm(self):
        """降溫也算還沒平衡（例如剛跑完較重的實驗，比暖機動作的平衡溫度還熱）。"""
        ok, why, rates = wu.is_warm(thist(*[31.0 - 0.1 * k for k in range(self.N)]))
        self.assertFalse(ok); self.assertIn("J0 -0.43", why)
        self.assertLess(rates[0], 0)

    def test_wrists_ignored(self):
        h = thist(*[[30.0, 30.0, 30.0, 33.0 + 0.3 * k, 34.0 + 0.3 * k, 35.0 + 0.3 * k] for k in range(self.N)])
        ok, why, rates = wu.is_warm(h)
        self.assertTrue(ok, why)
        self.assertGreater(min(rates[3:]), 1.0)                  # 手腕還在升（+1.29），只記錄

    def test_one_judge_joint_rising(self):
        h = thist(*[[30.0, 30.0 + 0.1 * k, 30.0, 30.0, 30.0, 30.0] for k in range(self.N)])
        ok, why, _ = wu.is_warm(h)
        self.assertFalse(ok); self.assertIn("J1", why); self.assertNotIn("J0", why)

    def test_missing_temperature(self):
        h = flat(self.N)
        h[-2]["T"] = list(h[-2]["T"]); h[-2]["T"][1] = float("nan")
        ok, why, rates = wu.is_warm(h)
        self.assertFalse(ok); self.assertIn("溫度缺資料：J1", why)
        self.assertTrue(math.isnan(rates[1]))
        h = flat(self.N + 1)
        h[0]["T"] = [float("nan")] * 6                           # 比最近 3 批還舊的批缺值不影響
        self.assertTrue(wu.is_warm(h)[0])
        h = flat(self.N)
        h[-1]["T"] = None                                         # 整個溫度欄沒有 → 缺資料
        self.assertFalse(wu.is_warm(h)[0])

    def test_bad_time(self):
        """批結束時刻缺值、沒有拉開或倒退（例如時鐘出錯）→ 速率 NaN → 未完成（預設拒絕）。"""
        h = flat(self.N)
        for r in h[-3:]:
            r["t_min"] = 5.0
        ok, why, _ = wu.is_warm(h)
        self.assertFalse(ok); self.assertIn("溫度缺資料", why)
        h = flat(self.N); h[-1]["t_min"] = h[-2]["t_min"] - 0.1   # 時刻倒退 → 預設拒絕
        self.assertFalse(wu.is_warm(h)[0])
        h = flat(self.N); h[-1]["t_min"] = None
        self.assertFalse(wu.is_warm(h)[0])
        h = flat(self.N); del h[-1]["t_min"]
        self.assertFalse(wu.is_warm(h)[0])

    def test_incomplete_block(self):
        """沒照計畫動的批不發熱，溫度會變平：判定軸最近 3 批有一批定速段數不足或缺值就不判定完成。"""
        h = thist(*([30.0] * self.N), n_seg=[20] * 6)
        self.assertTrue(wu.is_warm(h)[0])
        h[-1]["n_seg"] = [20, 4, 20, 2, 2, 2]                    # 中途停止：J1 只剩 4 段（手腕不判定）
        ok, why, _ = wu.is_warm(h)
        self.assertFalse(ok); self.assertIn("批不完整", why); self.assertIn("J1", why); self.assertNotIn("J3", why)
        for bad_val in (None, "", float("nan")):
            h = thist(*([30.0] * self.N), n_seg=[20] * 6)
            h[-1]["n_seg"] = [20, bad_val, 20, 20, 20, 20]
            ok, why, _ = wu.is_warm(h)
            self.assertFalse(ok); self.assertIn("批不完整", why); self.assertIn("J1", why)
        h = thist(*([30.0] * self.N), n_seg=[20] * 6)
        h[-4]["n_seg"] = [0] * 6                                 # 比最近 3 批還舊：不影響
        self.assertTrue(wu.is_warm(h)[0])

    def test_bad_threshold_refused(self):
        for bad in (None, 0, -0.3, float("nan"), float("inf"), "0.3", True):
            with self.subTest(rate_max=bad):
                self.assertFalse(wf.temperature_settled(flat(self.N), rate_max=bad)[0])

    def test_no_judge_joint_refused(self):
        """判定軸是空的：不能因為「沒有軸還在升溫」就判定完成（預設拒絕）。"""
        ok, why, _ = wf.temperature_settled(flat(self.N), joints=())
        self.assertFalse(ok)
        self.assertEqual(why, "沒有判定軸")

    def test_replay_real_warmups(self):
        """
        11/30、12/10 上午、12/10 下午三次實際暖機：舊規則（看 B30）都在第 4 批判定完成，
        新規則就算最少批數放寬到紀錄的批數，也因為溫度還在升（0.4～1.9 °C/10 分）不會判定完成。
        """
        for name, h in (("1130", H1130), ("1210am", H1210_AM), ("1210pm", H1210_PM)):
            with self.subTest(name=name):
                ok, why, _ = wf.temperature_settled(h, min_blocks=len(h))
                self.assertFalse(ok); self.assertIn("溫度還在變", why)
                self.assertFalse(any(wu.is_warm(h[:k])[0] for k in range(1, len(h) + 1)))
        self.assertEqual([wf.b30_converged(H1130[:k])[0] for k in range(1, 6)], [False, False, False, True, True])
        self.assertGreater(min(wf.temp_rates(H1210_PM)[:3]), 1.5)        # 下午第 4 批還在升 +1.6～1.9
        self.assertGreater(min(wf.temp_rates(H1130)[:3]), 0.7)           # 11/30 第 5 批 +0.75～0.92

    def test_lag_phase_needs_min_blocks(self):
        """
        熱機開始時溫升先慢後快，加上讀值約變 0.1 °C 才更新（J1 前兩批讀值根本沒動）：12/10 上午第 3 批三軸速率都 < 0.3
        （最少批數若是 3，第 3 批、7 分鐘就判定完成），第 4 批又升到 J0 +0.44、J2 +0.49 —— 所以最少 6 批。
        """
        ok, why, r = wf.temperature_settled(H1210_AM[:3], min_blocks=3)
        self.assertTrue(ok, why)
        self.assertLess(max(r[:3]), 0.3)
        self.assertGreater(max(wf.temp_rates(H1210_AM[:4])[:3]), 0.4)
        self.assertGreaterEqual(wu.MIN_BLOCKS, 6)

    def test_exponential_approach(self):
        """
        冷機開始（指數接近平衡，時間常數 25 分、共升 4 °C，類似 12/10 下午）：每批用整批的平均溫度（同上機的
        block_temperatures；比批結束的瞬時溫度落後約半批）→ 約 47 分判定完成（用瞬時溫度是約 44 分），
        判定時離平衡 < 0.75 °C，前一批還沒完成。
        """
        tau, rise = 25.0, 4.0
        temps = [30.0 - rise * (tau / DT) * (math.exp(-DT * k / tau) - math.exp(-DT * (k + 1) / tau)) for k in range(40)]
        h = thist(*temps)
        k = next(i for i in range(len(h)) if wu.is_warm(h[:i + 1])[0])
        self.assertTrue(40.0 < h[k]["t_min"] < 48.0, h[k]["t_min"])
        self.assertAlmostEqual(h[k]["t_min"], 20 * DT)                      # 第 20 批、46.7 分
        self.assertLess(30.0 - temps[k], 0.75)
        self.assertFalse(wu.is_warm(h[:k])[0])

    def test_stepped_readings(self):
        """
        真機溫度讀值約變 0.1 °C 才更新一次（12/10：相鄰平台差 0.11～0.13 °C，溫升慢時平台 6～7 分鐘），
        3 批窗口算出的速率會跳。冷機開始（τ 25 分、共升 4 °C）、讀值 0.12 °C 一階、24 種起始相位，每秒一點、整批平均：
        都在最少批數之後判定，判定時真實溫度離平衡 < 1 °C（模擬約 0.62～0.75 °C；平滑讀值 0.62 °C）。
        """
        tau, rise, step, nb = 25.0, 4.0, 0.12, 40
        n = int(round(nb * DT * 60.0))
        true = 30.0 - rise * np.exp(-((np.arange(n) + 0.5) / 60.0) / tau)     # 每秒一點
        for phase in np.linspace(0.0, step, 24, endpoint=False):
            with self.subTest(phase=round(float(phase), 3)):
                shown = phase + step * np.floor((true - phase) / step)          # 讀值：跨過一階才更新
                h = thist(*[float(x) for x in shown.reshape(nb, -1).mean(axis=1)])
                k = next((i for i in range(nb) if wu.is_warm(h[:i + 1])[0]), None)
                self.assertIsNotNone(k)
                self.assertGreaterEqual(k + 1, wu.MIN_BLOCKS)
                self.assertLess(rise * math.exp(-h[k]["t_min"] / tau), 1.0, h[k]["t_min"])


class LegacyB30(unittest.TestCase):
    """11/30～12/10 的停止條件（看 B30）：12/14 起上機不用，留在 warmup_fit 給 11/26 的分析重播。算式不變。"""
    W = (25.6, 19.5, 27.3, 2.6, 2.3, 3.0)

    def test_min_blocks(self):
        ok, why, _ = wf.b30_converged(hist(self.W, self.W, self.W))
        self.assertFalse(ok); self.assertIn("最少批數", why)
        ok, why, _ = wf.b30_converged(hist(self.W, self.W, self.W, self.W))
        self.assertTrue(ok, why)

    def test_stable_and_drifting(self):
        rows = [(30.5, 23.4, 32.3, 3.0, 2.8, 4.0), self.W, [x * 1.01 for x in self.W], [x * 0.995 for x in self.W]]
        ok, why, sp = wf.b30_converged(hist(*rows))
        self.assertTrue(ok, why)
        self.assertLess(sp[0], wf.B30_STABLE_FRAC[0])
        rows = [self.W, (27.4, 19.1, 27.5, 2.8, 2.4, 3.3), (25.9, 19.7, 27.2, 2.7, 2.4, 2.9), (25.6, 19.5, 27.3, 2.6, 2.3, 3.0)]
        ok, why, _ = wf.b30_converged(hist(*rows))              # 同溫度下 J0 還在降 6.7%
        self.assertFalse(ok); self.assertIn("J0", why)

    def test_noise_widens_limit_with_cap(self):
        rows = hist(self.W, self.W, (25.6, 19.5 * 1.07, 27.3, 2.6, 2.3, 3.0), self.W)
        self.assertFalse(wf.b30_converged(rows)[0])              # J1 差 7% > 5%
        for h in rows:
            h["sd_B"] = [0.3, 19.5 * 0.04, 0.3, 0.1, 0.1, 0.1]  # J1 每批 sd 4% → 門檻 8%
        self.assertTrue(wf.b30_converged(rows)[0])
        rows = hist(self.W, self.W, self.W, self.W)
        for h in rows:
            h["sd_B"] = [x * 0.08 for x in self.W]               # 每批 sd 8% → 2×sd 16%，上限 10%
        lim = wf.b30_limits(rows)
        self.assertAlmostEqual(lim[1], wf.B30_LIMIT_CAP)
        rows[-1]["B"] = list(rows[-1]["B"]); rows[-1]["B"][1] *= 1.12
        ok, why, _ = wf.b30_converged(rows)                      # J1 差 12% > 10%
        self.assertFalse(ok); self.assertIn("J1", why)

    def test_missing_and_incomplete(self):
        rows = copy.deepcopy(H1130)
        for h in rows:
            h["T"][0] = float("nan")
        ok, why, _ = wf.b30_converged(rows)
        self.assertFalse(ok); self.assertIn("缺資料", why); self.assertIn("J0", why)
        rows = hist(self.W, self.W, self.W, self.W)
        for h in rows:
            h["n_seg"] = [20] * 6
        rows[-1]["n_seg"] = [20, 4, 20, 2, 2, 2]
        ok, why, _ = wf.b30_converged(rows)
        self.assertFalse(ok); self.assertIn("批不完整", why)

    def test_replay_1130(self):
        """11/30 實際暖機：舊規則在第 4 批（9.3 分鐘）判定 B30 穩定；J0 的 B30 五批只差 < 1%。"""
        got = [wf.b30_converged(H1130[:k])[0] for k in range(1, 6)]
        self.assertEqual(got, [False, False, False, True, True])
        b30 = [wu.compensate(h["B"], h["T"])[0] for h in H1130]
        self.assertLess((max(b30) - min(b30)) / np.mean(b30), 0.01)


class TempCoef(unittest.TestCase):
    def test_recovers_k(self):
        T = [27.0, 28.0, 29.0, 30.0, 31.0]
        rows = [dict(B=[26.0 * (1 - 0.035 * (t - 30))] * 6, T=[t] * 6, sd_B=[0.3] * 6) for t in T]
        k, sd = wf.fit_temp_coef(rows, 0)
        self.assertAlmostEqual(k, -0.035, delta=0.002)
        lines, out = wf.temp_coef_report(rows)
        self.assertTrue(out[0]["ok"])

    def test_too_little_temperature_change(self):
        rows = [dict(B=[26.0] * 6, T=[30.0 + 0.1 * i] * 6, sd_B=[0.3] * 6) for i in range(4)]
        self.assertIsNone(wf.fit_temp_coef(rows, 0))

    def test_1130_flags_or_passes(self):
        lines, out = wf.temp_coef_report(H1130)
        self.assertEqual(len(lines), 3)
        self.assertTrue(out[0]["ok"])                             # 11/30 暖機 J0 −3.4 ± 1.6 %/°C，和 −3.3 一致
        self.assertIsNone(out[2]["ok"])                           # J2 −7.9 ± 2.2：差 3.8 但在 2σ 內，不下結論

    def test_tiny_sd_does_not_crash(self):
        """不完整的批 sd_B 可能 ~1e-13（兩點剛好連成直線）：以前 np.linalg.solve 會丟 LinAlgError。"""
        rows = copy.deepcopy(H1130)
        rows[3]["sd_B"][0] = 1e-13
        lines, out = wf.temp_coef_report(rows)
        self.assertEqual(len(lines), 3)
        f = wf.fit_temp_coef(rows, 0)
        self.assertTrue(f is None or all(math.isfinite(x) for x in f))

    def test_clear_mismatch_flagged(self):
        T = [27.0, 28.0, 29.0, 30.0, 31.0]
        rows = [dict(B=[26.0 * (1 - 0.08 * (t - 30))] * 6, T=[t] * 6, sd_B=[0.05] * 6) for t in T]
        self.assertFalse(wf.temp_coef_report(rows)[1][0]["ok"])


class Temperature(unittest.TestCase):
    def test_abort(self):
        r = dict(T_max=[30.0, 41.0, float("nan"), 39.9, 40.0, 20.0])
        self.assertEqual(wu.temperature_abort(r, 40.0), [1, 4])

    def write(self, d, name, header, rows):
        p = os.path.join(d, name)
        with open(p, "w", encoding="utf-8", newline="") as fh:
            fh.write(",".join(header) + "\n" + "\n".join(",".join(r) for r in rows) + "\n")
        return p

    def test_block_temperatures_invalid_samples(self):
        """空白、nan、±inf、"None"、0（控制器讀不到時可能回傳）、9.9 都算讀不到，不算進平均與最大值；10.0 剛好有效。"""
        self.assertEqual(wu.TEMP_MIN_VALID_C, 10.0)
        cols = [f"joint_temp_{j}" for j in range(6)]
        rows = [["30", "", "0.0", "nan", "10.0", "9.9"],
                ["32", "31", "30", "30", "30", "35"],
                ["34", "33", "32", "31", "20", "30"],
                ["inf", "-inf", "None", "30.5", "20", "32.5"]]
        with tempfile.TemporaryDirectory() as d:
            mean, mx, bad, n = wu.block_temperatures(self.write(d, "t.csv", cols, rows))
            self.assertEqual(n, 4)
            self.assertEqual(bad, [1, 2, 2, 1, 0, 1])
            for got, want in zip(mean, [32.0, 32.0, 31.0, 30.5, 20.0, 32.5]):
                self.assertAlmostEqual(got, want)
            self.assertEqual(mx, [34.0, 33.0, 32.0, 31.0, 30.0, 35.0])
            mean, mx, bad, n = wu.block_temperatures(self.write(d, "none.csv", ["timestamp"], [["0.0"], ["0.008"]]))
            self.assertEqual((n, bad), (2, [2] * 6))                # 沒有溫度欄：每一筆都算讀不到
            self.assertTrue(all(math.isnan(x) for x in mean + mx))

    def test_unreadable(self):
        ok = [30.0] * 6
        self.assertEqual(wu.temperature_unreadable(dict(T_max=ok, T_invalid=[0] * 6)), [])
        self.assertEqual(wu.temperature_unreadable(dict(T_max=[30.0, float("nan")] + ok[2:], T_invalid=[0] * 6)), [1])
        self.assertEqual(wu.temperature_unreadable(dict(T_max=ok, T_invalid=[0, 0, 3, 0, 0, 1])), [2, 5])
        self.assertEqual(wu.temperature_unreadable(dict(T_max=ok)), list(range(6)))           # 預設拒絕
        self.assertEqual(wu.temperature_unreadable(dict(T_invalid=[0] * 6)), list(range(6)))


def no_network(*a, **k):
    raise RuntimeError("測試中禁止任何網路連線")


class FakeClock:
    """假的 time 模組：每呼叫一次 time() 前進 step 秒（約一批的長度），sleep 不等待 —— t_min 才像真的上機（每批約 2.3 分）。"""

    def __init__(self, step=140.0):
        self.t, self.step = 1.0e9, step

    def time(self):
        self.t += self.step
        return self.t

    def monotonic(self):
        self.t += self.step
        return self.t

    def sleep(self, s):
        pass


class FakeLogger:
    """
    假的 RtdeLogger：start() 時把模擬好的一批 CSV 複製到 csv_path；姿態停在 SIX。
    src_seq：第 k 個 logger 用的 CSV（None = 一律 src）。sf_seq：第 k 個 logger 的速度滑桿值（None = 一律 100%）。
    instances：記錄每個 logger，檢查都有 stop。
    """
    src = None
    src_seq = None
    sf_seq = None
    instances = []

    def __init__(self, ip, hz, csv_path, *a, **k):
        self.csv_path, self.error, self.stopped = csv_path, None, False
        self.started_ok = threading.Event()
        self.last_q_full = [math.radians(x) for x in Q0]
        n = len(FakeLogger.instances)
        self.last_speed_fraction = 1.0 if FakeLogger.sf_seq is None else FakeLogger.sf_seq[n]
        self.src = FakeLogger.src if FakeLogger.src_seq is None else FakeLogger.src_seq[n]
        FakeLogger.instances.append(self)

    def start(self):
        shutil.copy(self.src, self.csv_path)
        self.started_ok.set()

    def stop(self):
        self.stopped = True


class MainOffline(unittest.TestCase):
    """main() 端對端，不連手臂：RtdeLogger、送指令、等待動作、中止、時鐘都換成假的，網路一律禁止。"""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        segs = six.plan_constvel(wu.BLOCK_SPEEDS, Q0)
        T, Q, QD, QDD = sim.trajectory(segs, "CONSTVEL", Q0)
        FakeLogger.src = os.path.join(cls.tmp, "sim_block.csv")
        sim.write_csv(FakeLogger.src, T, Q, QD, QDD, noise_a=0.0)
        df = pd.read_csv(FakeLogger.src)
        cls.df = df
        cols = [f"joint_temp_{j}" for j in range(6)]
        cls.n_rows = len(df)
        csvs = dict(hot=df.assign(**{c: 51.0 for c in cols}),        # 超過溫度上限 50 °C
                    notemp=df.assign(**{c: None for c in cols}),     # 溫度欄空白（讀不到）
                    zerotemp=df.assign(**{c: 0.0 for c in cols}))    # 控制器讀不到時回傳 0
        one = df.copy()
        one.loc[len(one) // 2, "joint_temp_2"] = 0.0                 # 只有 J2 一筆是 0，其他都正常
        csvs["onezero"] = one
        hot1 = df.copy()
        hot1.loc[len(hot1) // 2, "joint_temp_0"] = 51.0              # 只有 J0 一筆超過上限：平均溫度幾乎不變
        csvs["onehot"] = hot1
        for name, d in csvs.items():
            setattr(cls, f"{name}_csv", os.path.join(cls.tmp, f"sim_{name}.csv"))
            d.to_csv(getattr(cls, f"{name}_csv"), index=False)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    @classmethod
    def temp_csv(cls, T):
        """整批六軸溫度都是 T 的模擬 CSV（同一個 T 只寫一次）。"""
        p = os.path.join(cls.tmp, f"sim_T{T:.4f}.csv")
        if not os.path.exists(p):
            cls.df.assign(**{f"joint_temp_{j}": T for j in range(6)}).to_csv(p, index=False)
        return p

    def patches(self, stage, out, wait=None, extra=()):
        self.sent, self.aborts = [], []
        FakeLogger.instances = []
        wait = wait or (lambda *a, **k: ("done", None, None))
        return [
            mock.patch.object(socket, "socket", no_network),
            mock.patch.object(builtins, "input", lambda *a, **k: wu.POSE),
            mock.patch.object(wu, "TEST_STAGE", stage),
            mock.patch.object(wu, "OUTPUT_DIR", out),
            mock.patch.object(wu, "rtde_receive", object()),
            mock.patch.object(wu, "time", FakeClock()),
            mock.patch.object(wu.vm, "RtdeLogger", FakeLogger),
            mock.patch.object(wu.vm, "send_urscript", lambda ip, s: self.sent.append(s)),
            mock.patch.object(wu.vm, "send_abort", lambda ip: self.aborts.append(ip)),
            mock.patch.object(wu.vm, "wait_for_motion_complete", wait),
        ] + list(extra)

    def run_main(self, stage, wait=None, extra=()):
        out = tempfile.mkdtemp(dir=self.tmp)
        with contextlib.ExitStack() as st:
            for p in self.patches(stage, out, wait, extra):
                st.enter_context(p)
            st.enter_context(contextlib.redirect_stdout(io.StringIO()))
            try:
                wu.main()
            except KeyboardInterrupt:
                self.fail("main() 應該自己處理 Ctrl+C（送 stopj、寫紀錄），不能往外丟")
        self.assertTrue(FakeLogger.instances and all(lg.stopped for lg in FakeLogger.instances),
                        "每個 RtdeLogger 最後都要 stop")
        runs = [d for d in os.listdir(out) if d.startswith("six_warmup_")]
        self.assertEqual(len(runs), 1)
        d = os.path.join(out, runs[0])
        with open(os.path.join(d, "warmup_history.json"), encoding="utf-8") as fh:
            h = json.load(fh)
        with open(os.path.join(d, "summary.txt"), encoding="utf-8") as fh:
            s = fh.read()
        return d, h, s

    def refused(self, extra):
        """設定錯誤：回傳印出的文字；不能連線、建資料夾或送指令。"""
        out, buf = tempfile.mkdtemp(dir=self.tmp), io.StringIO()
        with contextlib.ExitStack() as st:
            for p in self.patches("FULL", out, extra=extra):
                st.enter_context(p)
            st.enter_context(contextlib.redirect_stdout(buf))
            wu.main()
        self.assertEqual(FakeLogger.instances, [])
        self.assertEqual(self.sent, [])
        self.assertEqual(os.listdir(out), [])
        return buf.getvalue()

    def test_full_converges_and_logs(self):
        d, h, s = self.run_main("FULL")
        self.assertEqual(h["result"], "暖機完成")
        self.assertEqual(len(h["history"]), wu.MIN_BLOCKS)          # 模擬每批相同、30 °C → 第 MIN_BLOCKS 批判定完成
        self.assertEqual(len(self.sent), wu.MIN_BLOCKS)
        self.assertEqual(self.aborts, [])
        for k, r in enumerate(h["history"]):
            self.assertTrue(os.path.isfile(os.path.join(d, f"block_{k + 1:02d}.csv")))
            self.assertEqual(len(r["B30"]), 6)
            self.assertEqual(len(r["rate"]), 6)
            self.assertEqual(len(r["spread"]), 6)
            self.assertEqual(r["n_seg"], [2 * len(wu.BLOCK_SPEEDS)] * 6)
            self.assertAlmostEqual(r["t_min"], 140.0 / 60.0 * (k + 1))   # 假時鐘：每批 140 秒
        self.assertEqual(h["history"][-1]["rate"][:3], [0.0] * 3)
        self.assertIn("結果: 暖機完成", s)
        self.assertIn("B30_0", s)
        self.assertIn("dT0", s)
        want = dict(stop_rule="temperature", n_rate_blocks=wu.N_RATE_BLOCKS, temp_rate_max=wu.TEMP_RATE_MAX,
                    min_blocks=wu.MIN_BLOCKS, min_seg=2 * len(wu.BLOCK_SPEEDS), max_minutes=wu.MAX_MINUTES,
                    temp_abort_c=wu.TEMP_ABORT_C, temp_min_valid_c=wu.TEMP_MIN_VALID_C)
        self.assertEqual({k: h[k] for k in want}, want)              # 判定用的設定都要存檔
        for old in ("b_stable_frac", "noise_k", "limit_cap", "n_stable_blocks"):
            self.assertNotIn(old, h)

    def test_settles_after_rise(self):
        """溫度先升後平（每批 140 秒）：第 6、7 批最近 3 批還升 0.45、0.25 °C，第 8 批只升 0.07 °C（+0.15 °C/10 分）才判定完成。"""
        temps = [30.0, 30.4, 30.8, 31.1, 31.35, 31.55, 31.6, 31.62, 31.63, 31.635]
        seq = [self.temp_csv(t) for t in temps]
        d, h, s = self.run_main("FULL", extra=[mock.patch.object(FakeLogger, "src_seq", seq)])
        self.assertEqual(h["result"], "暖機完成")
        self.assertEqual(len(h["history"]), 8)
        self.assertEqual(len(self.sent), 8)
        self.assertAlmostEqual(h["history"][-1]["rate"][0], 0.07 / (2 * 140.0 / 60.0) * 10, places=6)
        self.assertGreater(h["history"][-2]["rate"][0], wu.TEMP_RATE_MAX)
        self.assertEqual(self.aborts, [])

    def test_rising_runs_to_max_minutes(self):
        """
        溫度一直升（每批 +0.2 °C）：不判定完成，再跑一批會超過 MAX_MINUTES 就停（20 分鐘、每批 140 秒 → 8 批、18.7 分）；
        結果以「達最長時間」開頭（健康指標認得）。以前用 ceil(20 分 / 預估) = 9 批，實際跑到 21 分。
        """
        t_block = six.estimate_total_time(six.plan_constvel(wu.BLOCK_SPEEDS, Q0), Q0, "CONSTVEL", Q0)
        n = wu.max_blocks_within(20.0, t_block)
        self.assertEqual(n, 8)
        self.assertGreater(n, wu.MIN_BLOCKS)
        seq = [self.temp_csv(30.0 + 0.2 * k) for k in range(n)]
        d, h, s = self.run_main("FULL", extra=[mock.patch.object(wu, "MAX_MINUTES", 20.0),
                                               mock.patch.object(FakeLogger, "src_seq", seq)])
        self.assertEqual(h["result"], "達最長時間 20 分鐘，溫度未穩定")
        self.assertTrue(h["result"].startswith(hi.WARM_OK))
        self.assertEqual(len(h["history"]), n)
        self.assertEqual(len(self.sent), n)
        self.assertLessEqual(h["history"][-1]["t_min"], 20.0)
        self.assertEqual(self.aborts, [])
        self.assertEqual(h["max_minutes"], 20.0)
        self.assertGreater(h["history"][-1]["rate"][0], 0.8)

    def test_slow_blocks_stop_by_wall_time(self):
        """
        每批比預估慢（假時鐘每批 210 秒）、MAX_MINUTES 27 分：看實際經過的時間，第 7 批（24.5 分）結束時
        再跑一批會到 28 分 > 27 分就停。拿掉迴圈內的檢查會照預估跑滿 11 批（38.5 分）；改成「時間到才停」
        或只用預估的每批時間（2.3 分）都會多跑到第 8 批（28 分 > 27 分）。
        """
        t_block = six.estimate_total_time(six.plan_constvel(wu.BLOCK_SPEEDS, Q0), Q0, "CONSTVEL", Q0)
        self.assertEqual(wu.max_blocks_within(27.0, t_block), 11)
        seq = [self.temp_csv(30.0 + 0.2 * k) for k in range(11)]
        d, h, s = self.run_main("FULL", extra=[mock.patch.object(wu, "MAX_MINUTES", 27.0),
                                               mock.patch.object(wu, "time", FakeClock(step=210.0)),
                                               mock.patch.object(FakeLogger, "src_seq", seq)])
        self.assertEqual(h["result"], "達最長時間 27 分鐘，溫度未穩定")
        self.assertTrue(h["result"].startswith(hi.WARM_OK))
        self.assertEqual(len(h["history"]), 7)
        self.assertEqual(len(self.sent), 7)
        self.assertAlmostEqual(h["history"][-1]["t_min"], 24.5)
        self.assertEqual(self.aborts, [])

    def test_time_short_of_min_blocks_not_warm(self):
        """
        MAX_MINUTES 15 分（預估剛好 6 批，放行），但每批 160 秒：第 5 批（13.3 分）結束時再跑一批會到 16 分 > 15 分就停。
        只跑了 5 批 < MIN_BLOCKS：結果標「停止（時間不足…）」，不以「達最長時間」開頭，健康指標不會把之後的定速當成熱機。
        """
        t_block = six.estimate_total_time(six.plan_constvel(wu.BLOCK_SPEEDS, Q0), Q0, "CONSTVEL", Q0)
        self.assertEqual(wu.max_blocks_within(15.0, t_block), wu.MIN_BLOCKS)
        seq = [self.temp_csv(30.0 + 0.2 * k) for k in range(wu.MIN_BLOCKS)]
        d, h, s = self.run_main("FULL", extra=[mock.patch.object(wu, "MAX_MINUTES", 15.0),
                                               mock.patch.object(wu, "time", FakeClock(step=160.0)),
                                               mock.patch.object(FakeLogger, "src_seq", seq)])
        self.assertEqual(h["result"], f"停止（時間不足：只跑了 5 批，未達最少 {wu.MIN_BLOCKS} 批）")
        self.assertFalse(h["result"].startswith(hi.WARM_OK))
        self.assertEqual(len(h["history"]), 5)
        self.assertEqual(len(self.sent), 5)
        self.assertLessEqual(h["history"][-1]["t_min"], 15.0)
        self.assertIn("結果: 停止（時間不足", s)
        self.assertEqual(self.aborts, [])

    def test_fast_blocks_run_all_planned(self):
        """
        每批比預估快（假時鐘每批 120 秒）、MAX_MINUTES 20 分：迴圈內的時間檢查都沒觸發（第 8 批 16 分 + 2.3 分 < 20 分），
        跑滿預估的最多 8 批後走 for-else，結果一樣以「達最長時間」開頭（和迴圈內停止同一個字串）。
        """
        seq = [self.temp_csv(30.0 + 0.2 * k) for k in range(8)]
        d, h, s = self.run_main("FULL", extra=[mock.patch.object(wu, "MAX_MINUTES", 20.0),
                                               mock.patch.object(wu, "time", FakeClock(step=120.0)),
                                               mock.patch.object(FakeLogger, "src_seq", seq)])
        self.assertEqual(h["result"], "達最長時間 20 分鐘，溫度未穩定")
        self.assertTrue(h["result"].startswith(hi.WARM_OK))
        self.assertEqual(len(h["history"]), 8)
        self.assertEqual(len(self.sent), 8)
        self.assertAlmostEqual(h["history"][-1]["t_min"], 16.0)
        self.assertEqual(self.aborts, [])

    def test_other_exception_still_aborts_and_logs(self):
        """
        送出指令後發生 Ctrl+C 以外的例外（第 2 批等待動作時、或第 2 批跑完分析時出錯）：仍送 stopj、寫出紀錄
        （結果「中止（例外）」）、每個 logger 都 stop，例外照樣往外丟。程式第 1 道防線是 except BaseException。
        """
        real_block_result = wu.block_result
        for where in ("wait", "analysis"):
            with self.subTest(where=where):
                calls = []

                def wait(*a, **k):
                    calls.append(1)
                    if where == "wait" and len(calls) == 2:
                        raise RuntimeError("假的等待錯誤")
                    return "done", None, None

                def block_result(path, *a, **k):
                    if where == "analysis" and len(calls) == 2:
                        raise RuntimeError("假的分析錯誤")
                    return real_block_result(path, *a, **k)

                out = tempfile.mkdtemp(dir=self.tmp)
                with contextlib.ExitStack() as st:
                    for p in self.patches("FULL", out, wait, [mock.patch.object(wu, "block_result", block_result)]):
                        st.enter_context(p)
                    st.enter_context(contextlib.redirect_stdout(io.StringIO()))
                    with self.assertRaises(RuntimeError):
                        wu.main()
                self.assertEqual(len(self.sent), 2)
                self.assertEqual(len(self.aborts), 1)                       # 有送 stopj
                self.assertTrue(FakeLogger.instances and all(lg.stopped for lg in FakeLogger.instances))
                runs = os.listdir(out)
                self.assertEqual(len(runs), 1)
                with open(os.path.join(out, runs[0], "warmup_history.json"), encoding="utf-8") as fh:
                    h = json.load(fh)
                self.assertEqual(h["result"], "中止（例外）")
                self.assertEqual(len(h["history"]), 1)

    def test_ctrl_c_still_aborts_and_logs(self):
        calls = []

        def wait(*a, **k):
            calls.append(1)
            if len(calls) == 2:
                raise KeyboardInterrupt
            return "done", None, None

        d, h, s = self.run_main("FULL", wait=wait)
        self.assertEqual(h["result"], "中止（Ctrl+C）")
        self.assertEqual(len(self.aborts), 1)                       # 有送 stopj
        self.assertEqual(len(h["history"]), 1)
        self.assertIn("中止（Ctrl+C）", s)

    def test_presend_check_fail_sends_nothing(self):
        """第 2 批送出前速度滑桿被調到 50%：第 2 批不送出，停止並寫紀錄。"""
        d, h, s = self.run_main("FULL", extra=[mock.patch.object(FakeLogger, "sf_seq", [1.0, 0.5])])
        self.assertEqual(h["result"], "停止（送出前檢查未通過）")
        self.assertEqual(len(self.sent), 1)
        self.assertEqual(len(h["history"]), 1)

    def test_motion_timeout_aborts(self):
        d, h, s = self.run_main("FULL", wait=lambda *a, **k: ("timeout", None, None))
        self.assertEqual(h["result"], "中止（第 1 批 timeout）")
        self.assertEqual(len(self.aborts), 1)                       # 有送 stopj
        self.assertEqual(len(self.sent), 1)
        self.assertEqual(h["history"], [])

    def test_over_temperature_stops(self):
        d, h, s = self.run_main("FULL", extra=[mock.patch.object(FakeLogger, "src", self.hot_csv)])
        self.assertTrue(h["result"].startswith("停止（溫度達上限"), h["result"])
        self.assertEqual(len(self.sent), 1)                         # 第 2 批不送
        self.assertEqual(len(h["history"]), 1)

    def test_unreadable_temperature_stops(self):
        """
        溫度讀不到（整批空白、整批回傳 0、只有一筆是 0）：temperature_abort 會跳過，所以要另外停 ——
        第 1 批跑完就停，不送第 2 批（以前會一直跑到 MAX_MINUTES，整段沒有溫度保護）。QUICK 也一樣。
        手臂已經停在姿態，不需要 stopj。
        """
        n = self.n_rows
        everyone = "、".join(f"J{j} 無效 {n}/{n} 筆" for j in range(6))
        cases = [("FULL", self.notemp_csv, f"停止（讀不到溫度：{everyone}）", [n] * 6),
                 ("FULL", self.zerotemp_csv, f"停止（讀不到溫度：{everyone}）", [n] * 6),
                 ("FULL", self.onezero_csv, f"停止（讀不到溫度：J2 無效 1/{n} 筆）", [0, 0, 1, 0, 0, 0]),
                 ("QUICK", self.notemp_csv, f"停止（讀不到溫度：{everyone}）", [n] * 6)]
        for stage, src, result, bad in cases:
            with self.subTest(stage=stage, src=os.path.basename(src)):
                d, h, s = self.run_main(stage, extra=[mock.patch.object(FakeLogger, "src", src)])
                self.assertEqual(h["result"], result)
                self.assertEqual(len(self.sent), 1)                  # 第 2 批不送
                self.assertEqual(len(h["history"]), 1)
                self.assertEqual(self.aborts, [])
                r = h["history"][0]
                self.assertEqual(r["T_invalid"], bad)
                self.assertEqual(r["n_rows"], n)
                self.assertIn(f"結果: {result}", s)
                if bad == [n] * 6:                                   # 0 不算進平均：不會出現 0 °C 的平均溫度
                    self.assertTrue(all(math.isnan(t) for t in r["T"] + r["T_max"]))

    def test_temperature_checks_come_before_completion(self):
        """
        前 MIN_BLOCKS − 1 批正常、最後一批只有一筆溫度有問題（平均溫度幾乎不變）：只看溫升速率的話這批就判定完成，
        但讀不到溫度、溫度上限都要先停 —— 鎖住檢查順序，以後把完成判定移到前面，這個測試會失敗。
        """
        n, good = self.n_rows, FakeLogger.src
        cases = [(self.onezero_csv, f"停止（讀不到溫度：J2 無效 1/{n} 筆）"),
                 (self.onehot_csv, "停止（溫度達上限：J0 51.0 °C）")]
        for src, result in cases:
            with self.subTest(src=os.path.basename(src)):
                seq = [good] * (wu.MIN_BLOCKS - 1) + [src]
                d, h, s = self.run_main("FULL", extra=[mock.patch.object(FakeLogger, "src_seq", seq)])
                ok, why, _ = wu.is_warm(h["history"])
                self.assertTrue(ok, why)                             # 前提：只看溫升速率的話已經判定完成
                self.assertEqual(h["result"], result)
                self.assertEqual(len(self.sent), wu.MIN_BLOCKS)
                self.assertEqual(len(h["history"]), wu.MIN_BLOCKS)
                self.assertEqual(self.aborts, [])

    def test_one_bad_sample_does_not_bias_temperature(self):
        """只有一筆是 0：平均與最高溫只用有效樣本（仍是 30 °C），B30 不被拉偏。"""
        d, h, s = self.run_main("FULL", extra=[mock.patch.object(FakeLogger, "src", self.onezero_csv)])
        r = h["history"][0]
        for j in range(6):
            self.assertAlmostEqual(r["T"][j], 30.0)
            self.assertAlmostEqual(r["T_max"][j], 30.0)

    def test_unset_temperature_settings_refuse(self):
        """TEMP_ABORT_C 或 TEMP_MIN_VALID_C 設成 None：不連線、不建資料夾、不送任何指令（預設拒絕）。"""
        for name in ("TEMP_ABORT_C", "TEMP_MIN_VALID_C"):
            with self.subTest(name=name):
                txt = self.refused([mock.patch.object(wu, name, None)])
                self.assertIn(f"[FAIL] {name} 尚未設定", txt)

    def test_bad_stop_rule_settings_refuse(self):
        """停止條件設定錯了暖機永遠判定不了完成（或算不出最多幾批）：一律拒絕執行（預設拒絕），QUICK 也一樣。"""
        cases = [("TEMP_RATE_MAX", None), ("TEMP_RATE_MAX", 0), ("TEMP_RATE_MAX", -0.3), ("TEMP_RATE_MAX", float("nan")),
                 ("TEMP_RATE_MAX", "0.3"), ("TEMP_RATE_MAX", True), ("TEMP_RATE_MAX", float("inf")),
                 ("TEMP_RATE_MAX", 30), ("TEMP_RATE_MAX", 1.01),                  # 打錯（0.30 → 30）等於沒有停止條件
                 ("N_RATE_BLOCKS", 1), ("N_RATE_BLOCKS", 2.5), ("N_RATE_BLOCKS", True), ("MIN_BLOCKS", 0),
                 ("MIN_BLOCKS", True), ("MIN_BLOCKS", None), ("MAX_MINUTES", None), ("MAX_MINUTES", 0),
                 ("MAX_MINUTES", -1), ("MAX_MINUTES", float("nan")), ("MAX_MINUTES", float("inf")), ("MAX_MINUTES", "90"),
                 ("MAX_MINUTES", True), ("MAX_MINUTES", 900), ("MAX_MINUTES", 120.5),   # 打錯會連續跑十幾小時
                 ("CONVERGE_JOINTS", ()), ("CONVERGE_JOINTS", None),
                 ("CONVERGE_JOINTS", (0, 6)), ("CONVERGE_JOINTS", (-1,)), ("CONVERGE_JOINTS", (True,)),
                 ("CONVERGE_JOINTS", "012"),
                 ("BLOCK_OVERHEAD_S", None), ("BLOCK_OVERHEAD_S", -1), ("BLOCK_OVERHEAD_S", float("nan")),
                 ("BLOCK_OVERHEAD_S", float("inf")), ("BLOCK_OVERHEAD_S", "3"), ("BLOCK_OVERHEAD_S", True)]
        for name, val in cases:
            with self.subTest(name=name, val=val):
                txt = self.refused([mock.patch.object(wu, name, val)])
                self.assertIn("[FAIL] 停止條件設定有誤", txt)
                self.assertIn(name, txt)
        quick = [("TEMP_RATE_MAX", None), ("TEMP_RATE_MAX", 30), ("MAX_MINUTES", 900), ("BLOCK_OVERHEAD_S", -1)]
        for name, val in quick:                           # QUICK 也在算批數、連線之前就檢查
            with self.subTest(stage="QUICK", name=name, val=val):
                txt = self.refused([mock.patch.object(wu, "TEST_STAGE", "QUICK"), mock.patch.object(wu, name, val)])
                self.assertIn("[FAIL] 停止條件設定有誤", txt)
                self.assertIn(name, txt)
        for minutes in (5.0, 13.0):                       # 13 分鐘：以前 ceil 算 6 批會放行，實際只跑得了 5 批
            with self.subTest(max_minutes=minutes):
                txt = self.refused([mock.patch.object(wu, "MAX_MINUTES", minutes)])
                self.assertIn("小於最少判定批數", txt)

    def test_no_offline_fit_on_robot(self):
        # 12/10 起溫度係數擬合只在分析端（analysis/analyze_run.py）：上機程式不做、不存
        self.assertFalse(hasattr(wu, "temp_coef_report") or hasattr(wu, "fit_temp_coef"))
        d, h, s = self.run_main("QUICK")
        self.assertEqual(h["result"], "QUICK 完成")
        self.assertNotIn("temp_coef_fit", h)
        self.assertNotIn("溫度係數", s)
        self.assertEqual(self.aborts, [])
        self.assertTrue(all(math.isnan(x) for x in h["history"][0]["rate"]))   # 1 批算不出速率（紀錄存 NaN）


if __name__ == "__main__":
    unittest.main()
