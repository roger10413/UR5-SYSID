# -*- coding: utf-8 -*-
"""
六軸暖機（robot/ur5_six_axis_warmup.py）的離線測試。
執行：python -m unittest discover -s tests -v

1. 一批的規劃：和鑑別程式同一個 plan_constvel，安全檢查（使用者視窗）通過，約 2.3 分鐘。
2. 模擬一批（剛體模型 + 已知摩擦）：block_result 算回 B、Tc 誤差 < 1%，溫度欄平均正確。
3. 溫度換算 B30、停止判定（11/30 版：看 B30、最少批數、J0 3%／J1 J2 5%、雜訊放寬、只看 J0～J2、缺資料、11/30 重播）。
4. 當天溫度係數擬合。
5. 溫度上限。
"""

import os
import sys
import math
import tempfile
import unittest

import numpy as np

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
        self.assertAlmostEqual(b[5], 3.5)                        # 溫度缺值不換算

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

    def test_clear_mismatch_flagged(self):
        T = [27.0, 28.0, 29.0, 30.0, 31.0]
        rows = [dict(B=[26.0 * (1 - 0.08 * (t - 30))] * 6, T=[t] * 6, sd_B=[0.05] * 6) for t in T]
        self.assertFalse(wu.temp_coef_report(rows)[1][0]["ok"])


class Temperature(unittest.TestCase):
    def test_abort(self):
        r = dict(T_max=[30.0, 41.0, float("nan"), 39.9, 40.0, 20.0])
        self.assertEqual(wu.temperature_abort(r, 40.0), [1, 4])


if __name__ == "__main__":
    unittest.main()
