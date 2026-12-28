# -*- coding: utf-8 -*-
"""
六軸定速 MID 連跑（robot/ur5_six_axis_repeat.py）的離線測試：假的 RtdeLogger、不送指令、禁止網路。
執行：python -m unittest tests.test_six_axis_repeat -v

1. 每一輪送出的 URScript 和 ident MID 完全相同；設定（IP、負載）和 ident、暖機一致。
2. 正常時跑滿 N 輪、每輪一個資料夾、只問一次確認。
3. 任一項檢查不過就停，不送下一輪：姿態、滑桿（送出前／執行中）、逾時、沒有動、溫度過高、讀不到溫度。
4. Ctrl+C、例外：送 stopj，不再送下一輪，logger 都 stop。
5. 輪數、負載、溫度設定錯誤或確認輸入不符：不連線、不送指令。
"""

import builtins
import contextlib
import csv
import io
import math
import os
import shutil
import socket
import sys
import tempfile
import threading
import unittest
from unittest import mock

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "robot"))

import ur5_six_axis_ident as six
import ur5_six_axis_repeat as rp
import ur5_six_axis_warmup as wu

Q0 = list(six.POSES["SIX"]["q_deg"])


def no_network(*a, **k):
    raise RuntimeError("測試中禁止任何網路連線")


class FakeTime:
    def sleep(self, s):
        pass


class FakeLogger:
    """第 k 個 logger 的行為由 plan[k] 覆寫：q（姿態）、sf（送出前滑桿）、held（全程滑桿）、temp（六軸溫度）、ready。"""
    plan = {}
    instances = []

    def __init__(self, ip, hz, csv_path, *a, **k):
        cfg = dict(q=Q0, sf=1.0, held=True, temp=[30.0] * 6, ready=True)
        cfg.update(FakeLogger.plan.get(len(FakeLogger.instances), {}))
        self.cfg, self.csv_path, self.error, self.stopped = cfg, csv_path, None, False
        self.started_ok = mock.Mock(wait=lambda timeout: cfg["ready"])
        self.last_q_full = [math.radians(x) for x in cfg["q"]]
        self.last_speed_fraction = cfg["sf"]
        FakeLogger.instances.append(self)

    def start(self):
        with open(self.csv_path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow([f"joint_temp_{j}" for j in range(6)])
            w.writerows([self.cfg["temp"]] * 3)

    def stop(self):
        self.stopped = True

    def speed_fraction_held(self):
        return self.cfg["held"]

    def summary(self):
        return "fake"


class Repeat(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def run_main(self, plan=None, n=3, wait=None, answers=("SIX", "1.30"), extra=(), raises=None):
        self.sent, self.aborts, self.asked = [], [], []
        FakeLogger.plan, FakeLogger.instances = plan or {}, []
        it, stamp = iter(answers), iter(range(10000))

        class FakeDatetime:                              # 每次呼叫都不同，資料夾名稱才不會重複
            @staticmethod
            def now():
                return rp_datetime(2026, 1, 1) + rp_delta(seconds=next(stamp))

        def fake_input(msg=""):
            self.asked.append(msg)
            return next(it)

        out = io.StringIO()
        ps = [mock.patch.object(socket, "socket", no_network), mock.patch.object(builtins, "input", fake_input),
              mock.patch.object(rp, "OUTPUT_DIR", self.tmp), mock.patch.object(rp, "rtde_receive", object()),
              mock.patch.object(rp, "N_RUNS", n), mock.patch.object(rp, "time", FakeTime()),
              mock.patch.object(rp, "datetime", FakeDatetime),
              mock.patch.object(rp.vm, "RtdeLogger", FakeLogger),
              mock.patch.object(rp.vm, "send_urscript", lambda ip, s: self.sent.append(s)),
              mock.patch.object(rp.vm, "send_abort", lambda ip: self.aborts.append(ip)),
              mock.patch.object(rp.vm, "wait_for_motion_complete", wait or (lambda lg, planned: ("done", planned, planned)))]
        with contextlib.ExitStack() as st:
            for p in ps + list(extra):
                st.enter_context(p)
            st.enter_context(contextlib.redirect_stdout(out))
            if raises:
                with self.assertRaises(raises):
                    rp.main()
            else:
                rp.main()
        self.assertTrue(all(lg.stopped for lg in FakeLogger.instances), "每個 logger 都要 stop")
        return out.getvalue()

    def runs(self):
        root = [d for d in os.listdir(self.tmp) if d.startswith("six_repeat_mid_")]
        self.assertEqual(len(root), 1)
        root = os.path.join(self.tmp, root[0])
        with open(os.path.join(root, "repeat_summary.txt"), encoding="utf-8") as fh:
            return [d for d in sorted(os.listdir(root)) if os.path.isdir(os.path.join(root, d))], fh.read()

    def test_same_motion_and_settings_as_ident(self):
        self.run_main(n=2)
        segs = six.plan_constvel(six.stage_config("CONSTVEL", "MID"), Q0)
        self.assertEqual(self.sent, [six.build_urscript(segs, "CONSTVEL", end_deg=Q0)] * 2)
        self.assertEqual((rp.ROBOT_IP, rp.PAYLOAD_KG, rp.POSE), (six.ROBOT_IP, six.PAYLOAD_KG, six.POSE))
        self.assertEqual(rp.ROBOT_IP, wu.ROBOT_IP)

    def test_full_run(self):
        self.run_main(n=12)
        dirs, s = self.runs()
        self.assertEqual((len(self.sent), len(dirs), len(self.asked), self.aborts), (12, 12, 2, []))
        self.assertTrue(all(d.startswith("six_constvel_six_p130_mid_") for d in dirs))
        self.assertIn("完成 12 輪", s)

    def test_stops_before_sending(self):
        bad_q = [Q0[0] + 1.0] + Q0[1:]
        for cfg in (dict(q=bad_q), dict(sf=0.5), dict(sf=None), dict(ready=False)):
            with self.subTest(cfg=cfg):
                shutil.rmtree(self.tmp); os.makedirs(self.tmp)
                self.run_main({1: cfg})
                self.assertEqual((len(self.sent), len(FakeLogger.instances)), (1, 2))
                self.assertGreaterEqual(len(self.aborts), 1)
                self.assertIn("停止（第 2 輪", self.runs()[1])

    def test_stops_after_run(self):
        for cfg in (dict(held=False), dict(temp=[30.0] * 5 + [50.0]), dict(temp=[30.0, 0.0] + [30.0] * 4),
                    dict(temp=[""] * 6)):
            with self.subTest(cfg=cfg):
                shutil.rmtree(self.tmp); os.makedirs(self.tmp)
                self.run_main({1: cfg})
                self.assertEqual((len(self.sent), len(FakeLogger.instances)), (2, 2))
                self.assertIn("正常完成: 1/3", self.runs()[1])
                self.assertGreaterEqual(len(self.aborts), 1)       # 滑桿拉到 0 時程式可能還留在控制器上

    def test_done_too_early_is_not_done(self):
        for frac, n_sent in ((0.5, 1), (0.89, 1), (0.95, 3), (float("nan"), 1)):
            with self.subTest(frac=frac):
                shutil.rmtree(self.tmp); os.makedirs(self.tmp)
                self.run_main(wait=lambda lg, planned: ("done", frac * planned, frac * planned))
                self.assertEqual((len(self.sent), bool(self.aborts)), (n_sent, n_sent == 1))

    def test_ctrl_c_after_motion(self):
        def stop(*a):
            raise KeyboardInterrupt
        self.run_main(extra=[mock.patch.object(rp, "temperature_problem", stop)])
        self.assertEqual(len(self.sent), 1)
        self.assertGreaterEqual(len(self.aborts), 1)

    def test_bad_motion_status_aborts(self):
        for status in ("timeout", "no_motion"):
            with self.subTest(status=status):
                shutil.rmtree(self.tmp); os.makedirs(self.tmp)
                self.run_main(wait=lambda *a, **k: (status, 9.0, 0.0))
                self.assertEqual((len(self.sent), bool(self.aborts)), (1, True))

    def test_ctrl_c_and_exception(self):
        def boom(exc):
            def f(*a, **k):
                raise exc
            return f
        self.run_main(wait=boom(KeyboardInterrupt()))
        self.assertEqual((len(self.sent), bool(self.aborts)), (1, True))
        self.assertIn("Ctrl+C", self.runs()[1])
        shutil.rmtree(self.tmp); os.makedirs(self.tmp)
        self.run_main(wait=boom(ValueError("x")), raises=ValueError)
        self.assertEqual((len(self.sent), bool(self.aborts)), (1, True))

    def test_refused_without_connecting(self):
        cases = [dict(n=n) for n in (0, -1, 16, 120, 2.0, True, None, "12")]
        cases += [dict(answers=("no",)), dict(answers=("SIX", "0")), dict(answers=("SIX", ""))]
        cases += [dict(extra=[mock.patch.object(rp, "PAYLOAD_KG", None)])]
        for kw in cases:
            with self.subTest(kw=str(kw)):
                self.run_main(**kw)
                self.assertEqual((self.sent, FakeLogger.instances, os.listdir(self.tmp)), ([], [], []))

    def test_temperature_defaults_to_problem(self):
        self.assertIsNotNone(rp.temperature_problem(os.path.join(self.tmp, "missing.csv")))
        p = os.path.join(self.tmp, "empty.csv")
        with open(p, "w", encoding="utf-8") as fh:
            fh.write("joint_temp_0\n")
        self.assertIsNotNone(rp.temperature_problem(p))
        with mock.patch.object(wu, "TEMP_ABORT_C", None):
            self.assertIsNotNone(rp.temperature_problem(p))


from datetime import datetime as rp_datetime, timedelta as rp_delta  # noqa: E402

if __name__ == "__main__":
    unittest.main()
