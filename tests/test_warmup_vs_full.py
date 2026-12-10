# -*- coding: utf-8 -*-
"""
暖機尾段 vs 六軸 FULL（analysis/health/warmup_vs_full.py）的離線測試：不連線、不動手臂。
執行：python -m unittest tests.test_warmup_vs_full -v

1. compare：差 = 尾段 / FULL − 1；NaN 不算；MDC 算不出來時 over = None；超過 MDC 才標記。
2. block_stats：變異係數與每批漂移；不到 2 批回傳 NaN。
3. find_warmup_days：只收「暖機完成／達最長時間」；批號與結束時刻（暖機開始 + t_min）。
4. 速度一致：暖機每批的速度組 = 健康指標 Tc、B30 的回歸速度（前提不成立，比較就沒有意義）。
"""

import json
import math
import os
import sys
import tempfile
import unittest
from datetime import datetime

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "robot"))
sys.path.insert(0, os.path.join(ROOT, "analysis", "health"))

import ur5_six_axis_warmup as wu
import health_index as hx
import warmup_vs_full as wf

NAN = float("nan")


class TestCompare(unittest.TestCase):
    def test_diff_and_flag(self):
        c = wf.compare([10.2, 10.2, 10.2], [10.0, 10.0], mdc=0.1, mean_base=10.0)
        self.assertAlmostEqual(c["diff_pct"], 2.0, places=9)
        self.assertAlmostEqual(c["mdc_pct"], 1.0, places=9)
        self.assertTrue(c["over"])
        self.assertEqual((c["n_tail"], c["n_full"]), (3, 2))

    def test_inside_mdc(self):
        c = wf.compare([10.05], [10.0], mdc=0.1, mean_base=10.0)
        self.assertFalse(c["over"])

    def test_nan_ignored(self):
        c = wf.compare([NAN, 9.9, 10.1], [NAN, 10.0], mdc=0.5, mean_base=10.0)
        self.assertAlmostEqual(c["tail"], 10.0, places=9)
        self.assertEqual(c["n_tail"], 2)
        self.assertAlmostEqual(c["diff_pct"], 0.0, places=9)

    def test_no_mdc_gives_none(self):
        self.assertIsNone(wf.compare([10.0], [10.0], mdc=NAN, mean_base=10.0)["over"])
        self.assertIsNone(wf.compare([], [10.0], mdc=0.1, mean_base=10.0)["over"])


class TestBlockStats(unittest.TestCase):
    def test_linear_drift(self):
        cv_, drift = wf.block_stats([10.0, 9.9, 9.8, 9.7, 9.6])
        self.assertAlmostEqual(drift, -0.1 / 9.8 * 100, places=6)
        self.assertGreater(cv_, 0)

    def test_too_few(self):
        self.assertTrue(all(math.isnan(x) for x in wf.block_stats([10.0])))


class TestFindWarmupDays(unittest.TestCase):
    def _make(self, root, name, result, blocks):
        d = os.path.join(root, "data_1210", "WARMUP", name)
        os.makedirs(d)
        hist = [dict(block=k, t_min=2.3 * k) for k in blocks]
        with open(os.path.join(d, "warmup_history.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(result=result, history=hist), fh, ensure_ascii=False)
        for k in blocks:
            open(os.path.join(d, f"block_{k:02d}.csv"), "w").close()

    def test_only_completed(self):
        with tempfile.TemporaryDirectory() as root:
            self._make(root, "six_warmup_full_20261210_090000", "暖機完成（第 5 批）", [1, 2, 3, 4, 5])
            self._make(root, "six_warmup_full_20261210_100000", "停止：溫度讀不到", [1])
            self._make(root, "six_warmup_quick_20261210_080000", "QUICK", [1])
            days = wf.find_warmup_days(root)
        self.assertEqual(len(days), 1)
        w = days[0]
        self.assertEqual(w["day"], "2026-12-10")
        self.assertEqual([k for k, _, _ in w["blocks"]], [1, 2, 3, 4, 5])
        k, _, t_end = w["blocks"][-1]
        self.assertEqual(t_end.replace(microsecond=0), datetime(2026, 12, 10, 9, 11, 30))


class TestFullsForWarmup(unittest.TestCase):
    def test_split_by_next_warmup(self):
        """同一天暖機兩次（12/10 午餐後重新暖機）：每次暖機只配到它之後、下一次暖機之前的 FULL。"""
        days = [dict(day="2026-12-10", t0=datetime(2026, 12, 10, 10, 49)),
                dict(day="2026-12-10", t0=datetime(2026, 12, 10, 14, 19)),
                dict(day="2026-12-11", t0=datetime(2026, 12, 11, 9, 0))]
        rows = [dict(day="2026-12-10", time=t, eligible=e) for t, e in
                (("10:30:00", 1), ("11:00:00", 1), ("13:00:00", 0), ("14:31:40", 1), ("15:20:08", 1))]
        rows.append(dict(day="2026-12-11", time="09:20:00", eligible=1))
        pick = lambda w: [r["time"] for r in wf.fulls_for_warmup(w, days, rows)]
        self.assertEqual(pick(days[0]), ["11:00:00"])                       # 暖機前、不算數的、下午的都不要
        self.assertEqual(pick(days[1]), ["14:31:40", "15:20:08"])
        self.assertEqual(pick(days[2]), ["09:20:00"])


class TestPremise(unittest.TestCase):
    def test_warmup_speeds_equal_fit_speeds(self):
        self.assertEqual(sorted(set(wu.BLOCK_SPEEDS)), sorted(hx.FIT_SPEEDS))

    def test_compares_only_tc_and_b(self):
        self.assertEqual(wf.HIS_CMP, ("Tc", "B"))   # 暖機沒有 0.02 rad/s，τ02 不能比


if __name__ == "__main__":
    unittest.main()
