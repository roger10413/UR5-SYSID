# -*- coding: utf-8 -*-
"""
六軸暖機（robot/ur5_six_axis_warmup.py）的離線測試。
執行：python -m unittest discover -s tests -v

1. 一批的規劃：和鑑別程式同一個 plan_constvel，安全檢查（使用者視窗）通過，約 2.3 分鐘。
2. 模擬一批（剛體模型 + 已知摩擦）：block_result 算回 B、Tc 誤差 < 1%，溫度欄平均正確。
3. 溫度換算 B30、停止判定（11/30 版：看 B30、最少批數、J0 3%／J1 J2 5%、雜訊放寬、只看 J0～J2、缺資料、11/30 重播）。
   溫度讀不到、批不完整都當缺資料；雜訊放寬的門檻有上限。
4. 當天溫度係數擬合（analysis/lib/warmup_fit；含 sd 極小時不丟例外）。
5. 溫度上限；溫度讀值檢查（空白、NaN、低於 TEMP_MIN_VALID_C 都算讀不到，不算進平均與最大值）。
6. main() 端對端（假的 RtdeLogger、不送指令、禁止網路）：FULL 判定完成並寫出紀錄；Ctrl+C 仍送 stopj 並寫出紀錄；
   上機程式不再做溫度係數擬合；第 2 批滑桿 50% 不送出；動作逾時送 stopj；超過溫度上限停止；
   溫度整批讀不到、整批回傳 0、只有一筆是 0 都在第 1 批後停止（QUICK 也是）；前 3 批正常、第 4 批只有一筆溫度
   有問題時先停、不判定完成（檢查順序）；溫度設定為 None 時拒絕執行。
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
        cls.n_rows = len(df)
        csvs = dict(hot=df.assign(**{c: 51.0 for c in cols}),        # 超過溫度上限 50 °C
                    notemp=df.assign(**{c: None for c in cols}),     # 溫度欄空白（讀不到）
                    zerotemp=df.assign(**{c: 0.0 for c in cols}))    # 控制器讀不到時回傳 0
        one = df.copy()
        one.loc[len(one) // 2, "joint_temp_2"] = 0.0                 # 只有 J2 一筆是 0，其他都正常
        csvs["onezero"] = one
        hot1 = df.copy()
        hot1.loc[len(hot1) // 2, "joint_temp_0"] = 51.0              # 只有 J0 一筆超過上限：平均溫度、B30 幾乎不變
        csvs["onehot"] = hot1
        for name, d in csvs.items():
            setattr(cls, f"{name}_csv", os.path.join(cls.tmp, f"sim_{name}.csv"))
            d.to_csv(getattr(cls, f"{name}_csv"), index=False)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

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
        want = dict(limit_cap=wu.LIMIT_CAP, n_stable_blocks=wu.N_STABLE_BLOCKS, min_seg=2 * len(wu.BLOCK_SPEEDS),
                    max_minutes=wu.MAX_MINUTES, temp_abort_c=wu.TEMP_ABORT_C, temp_min_valid_c=wu.TEMP_MIN_VALID_C)
        self.assertEqual({k: h[k] for k in want}, want)              # 判定用的設定都要存檔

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
        第 1～3 批正常、第 4 批只有一筆溫度有問題（B30 幾乎不變）：只看 B30 的話第 4 批就判定完成，
        但讀不到溫度、溫度上限都要先停 —— 鎖住檢查順序，以後把完成判定移到前面，這個測試會失敗。
        """
        n, good = self.n_rows, FakeLogger.src
        cases = [(self.onezero_csv, f"停止（讀不到溫度：J2 無效 1/{n} 筆）"),
                 (self.onehot_csv, "停止（溫度達上限：J0 51.0 °C）")]
        for src, result in cases:
            with self.subTest(src=os.path.basename(src)):
                seq = [good] * (wu.MIN_BLOCKS - 1) + [src]
                d, h, s = self.run_main("FULL", extra=[mock.patch.object(FakeLogger, "src_seq", seq)])
                ok, why, _ = wu.is_converged(h["history"])
                self.assertTrue(ok, why)                             # 前提：只看 B30 的話已經判定完成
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
                out, buf = tempfile.mkdtemp(dir=self.tmp), io.StringIO()
                with contextlib.ExitStack() as st:
                    for p in self.patches("FULL", out, extra=[mock.patch.object(wu, name, None)]):
                        st.enter_context(p)
                    st.enter_context(contextlib.redirect_stdout(buf))
                    wu.main()
                self.assertIn(f"[FAIL] {name} 尚未設定", buf.getvalue())
                self.assertEqual(FakeLogger.instances, [])
                self.assertEqual(self.sent, [])
                self.assertEqual(os.listdir(out), [])

    def test_no_offline_fit_on_robot(self):
        # 12/10 起溫度係數擬合只在分析端（analysis/analyze_run.py）：上機程式不做、不存
        self.assertFalse(hasattr(wu, "temp_coef_report") or hasattr(wu, "fit_temp_coef"))
        d, h, s = self.run_main("QUICK")
        self.assertEqual(h["result"], "QUICK 完成")
        self.assertNotIn("temp_coef_fit", h)
        self.assertNotIn("溫度係數", s)
        self.assertEqual(self.aborts, [])


if __name__ == "__main__":
    unittest.main()
