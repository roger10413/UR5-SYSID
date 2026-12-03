# -*- coding: utf-8 -*-
"""
六軸暖機（robot/ur5_six_axis_warmup.py）的離線測試。
執行：python -m unittest discover -s tests -v

1. 一批的規劃：和鑑別程式同一個 plan_constvel，安全檢查（使用者視窗）通過，約 2.3 分鐘。
2. 模擬一批（剛體模型 + 已知摩擦）：block_result 算回 B、Tc 誤差 < 1%，溫度欄平均正確。
3. 溫度換算 B30、停止判定（11/30 版：看 B30、最少批數、J0 3%／J1 J2 5%、雜訊放寬、只看 J0～J2、缺資料、11/30 重播）。
   溫度讀不到、批不完整都當缺資料；雜訊放寬的門檻有上限。
4. 當天溫度係數擬合（含 sd 極小時不丟例外）。
5. 溫度上限。
6. main() 端對端（假的 RtdeLogger、不送指令、禁止網路）：FULL 判定完成並寫出紀錄；Ctrl+C 仍送 stopj 並寫出紀錄；
   溫度係數擬合出錯也照樣寫出紀錄；第 2 批滑桿 50% 不送出；動作逾時送 stopj；超過溫度上限停止；
   溫度讀不到時跑到批數上限（目前的行為）。每個 RtdeLogger 最後都要 stop。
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
import sim_six_axis as sim

Q0 = list(six.POSES["SIX"]["q_deg"])


def hist(*rows, T=30.0):
    """溫度預設 30 °C（B30 = B），不給 sd_B → 門檻就是 B_STABLE_FRAC。"""
    return [dict(B=list(r), T=[T] * 6) for r in rows]


# 11/30 暖機 FULL 實際 5 批（warmup_history.json，程式自己的 0.05～0.20 速度範圍）
H1130 = [
    dict(B=[28.848, 21.860, 28.969, 2.947, 2.578, 3.805], sd_B=[0.320, 0.538, 0.317, 0.121, 0.090, 0.125],
         T=[27.38, 28.15, 29.04, 33.11, 33.57, 33.24]),
    dict(B=[28.611, 20.966, 28.801, 2.848, 2.710, 3.832], sd_B=[0.336, 0.657, 0.457, 0.135, 0.061, 0.125],
         T=[27.56, 28.30, 29.22, 33.42, 34.04, 33.75]),
    dict(B=[28.318, 21.136, 28.181, 2.886, 2.711, 3.828], sd_B=[0.314, 0.512, 0.309, 0.127, 0.098, 0.143],
         T=[27.77, 28.52, 29.41, 33.75, 34.47, 34.24]),
    dict(B=[28.137, 21.188, 27.813, 2.769, 2.604, 3.929], sd_B=[0.313, 0.565, 0.212, 0.134, 0.100, 0.127],
         T=[27.98, 28.70, 29.58, 34.05, 34.89, 34.70]),
    dict(B=[28.041, 20.949, 27.421, 2.844, 2.615, 3.925], sd_B=[0.255, 0.373, 0.520, 0.113, 0.092, 0.117],
         T=[28.20, 28.91, 29.76, 34.35, 35.30, 35.14]),
]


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
        """B 完全照 k 隨溫度降：原始 B 一直降，B30 不變。"""
        T = [27.0, 27.6, 28.2, 28.8, 29.4]
        rows = [dict(B=[26.0 * (1 + wu.B_TEMP_COEF[j] * (t - 30)) for j in range(6)], T=[t] * 6) for t in T]
        raw = (rows[-3]["B"][0] - rows[-1]["B"][0]) / rows[-1]["B"][0]
        self.assertGreater(raw, 0.03)                            # 舊版（原始 B、3%）會判定未收斂
        ok, why, sp = wu.is_converged(rows)
        self.assertTrue(ok, why)
        self.assertLess(max(sp[:3]), 1e-9)


class Converged(unittest.TestCase):
    W = (25.6, 19.5, 27.3, 2.6, 2.3, 3.0)

    def test_min_blocks(self):
        ok, why, _ = wu.is_converged(hist(self.W, self.W, self.W))
        self.assertFalse(ok); self.assertIn("最少批數", why)
        ok, why, _ = wu.is_converged(hist(self.W, self.W, self.W, self.W))
        self.assertTrue(ok, why)

    def test_stable(self):
        rows = [(30.5, 23.4, 32.3, 3.0, 2.8, 4.0), self.W, [x * 1.01 for x in self.W], [x * 0.995 for x in self.W]]
        ok, why, sp = wu.is_converged(hist(*rows))
        self.assertTrue(ok, why)
        self.assertLess(sp[0], wu.B_STABLE_FRAC[0])

    def test_big_joint_drifting(self):
        rows = [self.W, (27.4, 19.1, 27.5, 2.8, 2.4, 3.3), (25.9, 19.7, 27.2, 2.7, 2.4, 2.9), (25.6, 19.5, 27.3, 2.6, 2.3, 3.0)]
        ok, why, _ = wu.is_converged(hist(*rows))   # 同溫度下 J0 還在降 6.7%
        self.assertFalse(ok); self.assertIn("J0", why)

    def test_j1_j2_looser_than_j0(self):
        rows = [self.W, self.W, (25.6, 19.5 * 1.04, 27.3 * 1.04, 2.6, 2.3, 3.0), self.W]
        ok, why, _ = wu.is_converged(hist(*rows))   # J1、J2 差 4% < 5%
        self.assertTrue(ok, why)

    def test_noise_widens_limit(self):
        rows = hist(self.W, self.W, (25.6, 19.5 * 1.07, 27.3, 2.6, 2.3, 3.0), self.W)
        self.assertFalse(wu.is_converged(rows)[0])                 # J1 差 7% > 5%
        for h in rows:
            h["sd_B"] = [0.3, 19.5 * 0.04, 0.3, 0.1, 0.1, 0.1]     # J1 每批 sd 4% → 門檻 8%
        ok, why, _ = wu.is_converged(rows)
        self.assertTrue(ok, why)

    def test_wrist_noise_ignored(self):
        rows = [self.W, self.W, (25.6, 19.5, 27.3, 2.9, 2.0, 4.0), self.W]
        ok, why, sp = wu.is_converged(hist(*rows))
        self.assertTrue(ok, why)
        self.assertGreater(sp[5], 0.2)

    def test_missing(self):
        rows = [self.W, self.W, self.W, (float("nan"),) + self.W[1:]]
        ok, why, _ = wu.is_converged(hist(*rows))
        self.assertFalse(ok); self.assertIn("缺資料", why)

    def test_missing_temperature_not_converged(self):
        """判定軸溫度讀不到：不能拿原始 B 當 B30 判定完成（11/30 資料原本會判定完成）。"""
        rows = copy.deepcopy(H1130)
        for h in rows:
            h["T"][0] = float("nan")
        ok, why, _ = wu.is_converged(rows)
        self.assertFalse(ok); self.assertIn("缺資料", why); self.assertIn("J0", why)

    def test_incomplete_block(self):
        rows = hist(self.W, self.W, self.W, self.W)
        for h in rows:
            h["n_seg"] = [20] * 6
        self.assertTrue(wu.is_converged(rows)[0])
        rows[-1]["n_seg"] = [20, 4, 20, 2, 2, 2]                # 中途停止：J1 只剩 4 段（手腕不判定）
        ok, why, _ = wu.is_converged(rows)
        self.assertFalse(ok); self.assertIn("批不完整", why); self.assertIn("J1", why)
        self.assertNotIn("J3", why)

    def test_limit_cap(self):
        rows = hist(self.W, self.W, self.W, self.W)
        for h in rows:
            h["sd_B"] = [x * 0.08 for x in self.W]              # 每批 sd 8% → 2×sd 16%，上限 10%
        lim = wu.stable_limits(rows)
        self.assertAlmostEqual(lim[1], wu.LIMIT_CAP)
        self.assertAlmostEqual(lim[0], wu.LIMIT_CAP)
        rows[-1]["B"] = list(rows[-1]["B"]); rows[-1]["B"][1] *= 1.12
        ok, why, _ = wu.is_converged(rows)                       # J1 差 12% > 10%：不能因為雜訊大就判定完成
        self.assertFalse(ok); self.assertIn("J1", why)

    def test_replay_1130(self):
        """11/30 實際暖機：新規則在第 4 批（9.3 分鐘）判定 B30 穩定；J0 的 B30 五批只差 < 1%。"""
        got = [wu.is_converged(H1130[:k])[0] for k in range(1, 6)]
        self.assertEqual(got, [False, False, False, True, True])
        b30 = [wu.compensate(h["B"], h["T"])[0] for h in H1130]
        self.assertLess((max(b30) - min(b30)) / np.mean(b30), 0.01)


class TempCoef(unittest.TestCase):
    def test_recovers_k(self):
        T = [27.0, 28.0, 29.0, 30.0, 31.0]
        rows = [dict(B=[26.0 * (1 - 0.035 * (t - 30))] * 6, T=[t] * 6, sd_B=[0.3] * 6) for t in T]
        k, sd = wu.fit_temp_coef(rows, 0)
        self.assertAlmostEqual(k, -0.035, delta=0.002)
        lines, out = wu.temp_coef_report(rows)
        self.assertTrue(out[0]["ok"])

    def test_too_little_temperature_change(self):
        rows = [dict(B=[26.0] * 6, T=[30.0 + 0.1 * i] * 6, sd_B=[0.3] * 6) for i in range(4)]
        self.assertIsNone(wu.fit_temp_coef(rows, 0))

    def test_1130_flags_or_passes(self):
        lines, out = wu.temp_coef_report(H1130)
        self.assertEqual(len(lines), 3)
        self.assertTrue(out[0]["ok"])                             # 11/30 暖機 J0 −3.4 ± 1.6 %/°C，和 −3.3 一致
        self.assertIsNone(out[2]["ok"])                           # J2 −7.9 ± 2.2：差 3.8 但在 2σ 內，不下結論

    def test_tiny_sd_does_not_crash(self):
        """不完整的批 sd_B 可能 ~1e-13（兩點剛好連成直線）：以前 np.linalg.solve 會丟 LinAlgError。"""
        rows = copy.deepcopy(H1130)
        rows[3]["sd_B"][0] = 1e-13
        lines, out = wu.temp_coef_report(rows)
        self.assertEqual(len(lines), 3)
        f = wu.fit_temp_coef(rows, 0)
        self.assertTrue(f is None or all(math.isfinite(x) for x in f))

    def test_clear_mismatch_flagged(self):
        T = [27.0, 28.0, 29.0, 30.0, 31.0]
        rows = [dict(B=[26.0 * (1 - 0.08 * (t - 30))] * 6, T=[t] * 6, sd_B=[0.05] * 6) for t in T]
        self.assertFalse(wu.temp_coef_report(rows)[1][0]["ok"])


class Temperature(unittest.TestCase):
    def test_abort(self):
        r = dict(T_max=[30.0, 41.0, float("nan"), 39.9, 40.0, 20.0])
        self.assertEqual(wu.temperature_abort(r, 40.0), [1, 4])


def no_network(*a, **k):
    raise RuntimeError("測試中禁止任何網路連線")


class FakeLogger:
    """
    假的 RtdeLogger：start() 時把模擬好的一批 CSV 複製到 csv_path；姿態停在 SIX。
    sf_seq：第 k 個 logger 的速度滑桿值（None = 一律 100%）。instances：記錄每個 logger，檢查都有 stop。
    """
    src = None
    sf_seq = None
    instances = []

    def __init__(self, ip, hz, csv_path, *a, **k):
        self.csv_path, self.error, self.stopped = csv_path, None, False
        self.started_ok = threading.Event()
        self.last_q_full = [math.radians(x) for x in Q0]
        n = len(FakeLogger.instances)
        self.last_speed_fraction = 1.0 if FakeLogger.sf_seq is None else FakeLogger.sf_seq[n]
        FakeLogger.instances.append(self)

    def start(self):
        shutil.copy(FakeLogger.src, self.csv_path)
        self.started_ok.set()

    def stop(self):
        self.stopped = True


class MainOffline(unittest.TestCase):
    """main() 端對端，不連手臂：RtdeLogger、送指令、等待動作、中止都換成假的，網路一律禁止。"""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        segs = six.plan_constvel(wu.BLOCK_SPEEDS, Q0)
        T, Q, QD, QDD = sim.trajectory(segs, "CONSTVEL", Q0)
        FakeLogger.src = os.path.join(cls.tmp, "sim_block.csv")
        sim.write_csv(FakeLogger.src, T, Q, QD, QDD, noise_a=0.0)
        df = pd.read_csv(FakeLogger.src)
        cols = [f"joint_temp_{j}" for j in range(6)]
        cls.hot_csv, cls.notemp_csv = os.path.join(cls.tmp, "sim_hot.csv"), os.path.join(cls.tmp, "sim_notemp.csv")
        df.assign(**{c: 51.0 for c in cols}).to_csv(cls.hot_csv, index=False)        # 超過溫度上限 50 °C
        df.assign(**{c: None for c in cols}).to_csv(cls.notemp_csv, index=False)     # 溫度欄空白（讀不到）

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def run_main(self, stage, wait=None, extra=()):
        out = tempfile.mkdtemp(dir=self.tmp)
        self.sent, self.aborts = [], []
        FakeLogger.instances = []
        wait = wait or (lambda *a, **k: ("done", None, None))
        patches = [
            mock.patch.object(socket, "socket", no_network),
            mock.patch.object(builtins, "input", lambda *a, **k: wu.POSE),
            mock.patch.object(wu, "TEST_STAGE", stage),
            mock.patch.object(wu, "OUTPUT_DIR", out),
            mock.patch.object(wu, "rtde_receive", object()),
            mock.patch.object(wu.vm, "RtdeLogger", FakeLogger),
            mock.patch.object(wu.vm, "send_urscript", lambda ip, s: self.sent.append(s)),
            mock.patch.object(wu.vm, "send_abort", lambda ip: self.aborts.append(ip)),
            mock.patch.object(wu.vm, "wait_for_motion_complete", wait),
        ] + list(extra)
        with contextlib.ExitStack() as st:
            for p in patches:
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

    def test_full_converges_and_logs(self):
        d, h, s = self.run_main("FULL")
        self.assertEqual(h["result"], "暖機完成")
        self.assertEqual(len(h["history"]), wu.MIN_BLOCKS)          # 模擬每批相同、30 °C → 第 4 批判定完成
        self.assertEqual(len(self.sent), wu.MIN_BLOCKS)
        self.assertEqual(self.aborts, [])
        for k, r in enumerate(h["history"]):
            self.assertTrue(os.path.isfile(os.path.join(d, f"block_{k + 1:02d}.csv")))
            self.assertEqual(len(r["B30"]), 6)
            self.assertEqual(len(r["limit"]), 6)
            self.assertEqual(r["n_seg"], [2 * len(wu.BLOCK_SPEEDS)] * 6)
        self.assertIn("結果: 暖機完成", s)
        self.assertIn("B30_0", s)
        self.assertIn("溫度係數", s)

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

    def test_unreadable_temperature_runs_to_cap(self):
        """
        溫度整批讀不到：B30 是 NaN、不判定完成，跑到批數上限（MAX_MINUTES 換算）。
        這是目前的行為：這段時間 temperature_abort 不會觸發（溫度上限無作用）。
        若改成「讀不到溫度就停止」，要改這個測試的斷言。
        """
        segs = six.plan_constvel(wu.BLOCK_SPEEDS, Q0)
        cap = math.ceil(10.0 * 60.0 / six.estimate_total_time(segs, Q0, "CONSTVEL", Q0))
        self.assertGreater(cap, wu.MIN_BLOCKS)                       # 溫度正常的話第 4 批就會判定完成
        d, h, s = self.run_main("FULL", extra=[mock.patch.object(FakeLogger, "src", self.notemp_csv),
                                               mock.patch.object(wu, "MAX_MINUTES", 10.0)])
        self.assertEqual(h["result"], "達最長時間 10 分鐘，未達穩定")
        self.assertEqual(len(h["history"]), cap)
        self.assertEqual(len(self.sent), cap)
        self.assertEqual(self.aborts, [])
        for r in h["history"]:
            self.assertTrue(all(math.isnan(r["B30"][j]) for j in (0, 1, 2)))
            self.assertTrue(all(math.isnan(t) for t in r["T_max"]))

    def test_fit_failure_does_not_block_logs(self):
        def boom(*a, **k):
            raise RuntimeError("測試用")

        d, h, s = self.run_main("QUICK", extra=[mock.patch.object(wu, "temp_coef_report", boom)])
        self.assertEqual(h["result"], "QUICK 完成")
        self.assertEqual(h["temp_coef_fit"], {})
        self.assertIn("溫度係數擬合失敗", s)
        self.assertEqual(self.aborts, [])


if __name__ == "__main__":
    unittest.main()
