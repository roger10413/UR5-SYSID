# -*- coding: utf-8 -*-
"""
取放情境鑑別（robot/ur5_pick_place_ident.py）的離線測試。
執行：python -m unittest tests.test_pick_place_offline -v

1. 幾何：下方姿態 IK（法蘭水平位置、姿態不變，高度降 APPROACH_DZ）、預設兩站（A 料盤工具垂直、B 斜治具）同高、六軸都動。
2. 規劃：動作順序、movej 定速段速度、六軸的定速窗口都落在最高速度的定速段內、整數馬達圈且 ≥ 3 圈；
   FULL 時間與速度上限；工具斜角上限（超過或未設定都中止）。
3. URScript：只含 ASCII、movej/movel 數量。
4. 名目剛體模型 = 模擬用的 Newton-Euler 扣掉轉子。
5. 模擬取放（剛體 + 已知摩擦）：搬運段定速分析算回 B、Tc；各速度檔的摩擦力矩 τ_f（friction_levels）等於 B·|qd| + Tc，
   配對依時間、只有單一方向的檔不列；少一段時配同一循環相鄰的那段、相隔太久的不配（12/14）；
   文字結果 B 只列 J0、速度印目標速度、每檔 2 對印兩對的差（不印 ±0.000）；全週期回歸算回 B、Tc、轉子。
"""
import math
import os
import sys
import tempfile
import unittest

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "robot"))
sys.path.insert(0, os.path.join(ROOT, "analysis", "six_axis"))

import ur5_pick_place_ident as pp
sys.path.insert(0, os.path.join(ROOT, "analysis", "lib"))
import arm_model as am  # noqa: E402
import pick_place_fit as ppf  # noqa: E402
import sim_six_axis as sim
import sim_pick_place as spp

OPEN = ([-999.0] * 6, [999.0] * 6)


class Geometry(unittest.TestCase):
    def test_lowered_pose(self):
        for name in ("A", "B"):
            up = pp.STATIONS[name]
            dn = pp.lowered_pose(up, pp.APPROACH_DZ)
            p0, p1 = pp.flange_pos(up), pp.flange_pos(dn)
            self.assertAlmostEqual(p0[0], p1[0], places=6)
            self.assertAlmostEqual(p0[1], p1[1], places=6)
            self.assertAlmostEqual(p0[2] - p1[2], pp.APPROACH_DZ, places=6)
            R0 = pp.six.fk_frames(np.radians(up))[6][:3, :3]
            R1 = pp.six.fk_frames(np.radians(dn))[6][:3, :3]
            self.assertLess(np.abs(R0 - R1).max(), 1e-9)

    def test_default_stations_machine_tending(self):
        A, B = pp.STATIONS["A"], pp.STATIONS["B"]
        self.assertAlmostEqual(pp.flange_pos(A)[2], pp.flange_pos(B)[2], delta=0.005)   # 兩站同高
        self.assertAlmostEqual(pp.tool_tilt_deg(A), 0.0, delta=1e-4)                     # A：料盤，工具垂直朝下
        self.assertGreater(pp.tool_tilt_deg(B), 10.0)                                   # B：斜治具
        self.assertLessEqual(pp.tool_tilt_deg(B), pp.TOOL_TILT_MAX_DEG)
        for j in range(6):
            self.assertGreaterEqual(abs(B[j] - A[j]), 15.0, f"J{j} 搬運行程太小")       # 六軸都動
        for q in (A, B):
            self.assertGreaterEqual(math.hypot(*pp.flange_pos(q)[:2]), 0.30)          # 不在底座正上方

    def test_tool_tilt(self):
        self.assertAlmostEqual(pp.tool_tilt_deg((180, -90, 70, -70, -90, 0)), 0.0, delta=1e-4)
        self.assertAlmostEqual(pp.tool_tilt_deg((180, -90, 70, -70, -70, 0)), 20.0, delta=1e-4)    # J4 側傾 20°
        self.assertAlmostEqual(pp.tool_tilt_deg((180, -90, 70, -60, -90, 0)), 10.0, delta=1e-4)    # 前後傾 10°


class Plan(unittest.TestCase):
    def test_sequence(self):
        moves, poses = pp.plan_pick_place([0.05, 0.1])
        kinds = [m["kind"] for m in moves]
        self.assertEqual(kinds, (["movel", "dwell", "movel", "movej"] * 2) * 2)
        mj = [m for m in moves if m["kind"] == "movej"]
        self.assertEqual([m["d"] for m in mj], [1, -1, 1, -1])
        for a, b in zip(moves[:-1], moves[1:]):                       # 動作首尾相接
            self.assertTrue(np.allclose(a["target_deg"], b["start_deg"]))
        self.assertTrue(np.allclose(moves[-1]["target_deg"], poses["A_up"]))
        m = mj[0]
        lead = max(abs(x) for x in m["qd_plateau"])
        self.assertAlmostEqual(lead, 0.05)
        self.assertAlmostEqual(m["qd_plateau"][0], 0.05)              # J0 是帶頭軸

    def test_windows_inside_plateau(self):
        W = pp.transfer_windows()
        rev = 360.0 / pp.GEAR_RATIO
        A, B = pp.STATIONS["A"], pp.STATIONS["B"]
        lead = math.radians(max(abs(b - a) for a, b in zip(A, B)))
        vmax, acc = max(pp.TRANSFER_SPEEDS), pp.TRANSFER_ACCEL
        f = (vmax ** 2 / (2 * acc) + vmax * pp.SETTLE_TIME) / lead
        for j in range(6):                                              # 六軸都有窗口
            self.assertIsNotNone(W[j], f"J{j}")
            lo, hi = W[j]
            n = (hi - lo) / rev
            self.assertAlmostEqual(n, round(n), places=6)
            self.assertGreaterEqual(round(n), 3, f"J{j}")
            lam = sorted(((x - A[j]) / (B[j] - A[j]) for x in (lo, hi)))
            self.assertGreaterEqual(lam[0], f - 1e-9); self.assertLessEqual(lam[1], 1 - f + 1e-9)

    def test_full_safe_and_time(self):
        moves, poses = pp.plan_pick_place(pp.stage_speeds("FULL"))
        ok, lines, _ = pp.safety_check(moves, poses, *OPEN)
        self.assertTrue(ok, "\n".join(lines))
        self.assertLess(pp.estimate_total_time(moves), 10 * 60)

    def test_unset_window_refuses(self):
        moves, poses = pp.plan_pick_place([0.05])
        ok, lines, _ = pp.safety_check(moves, poses, (None,) * 6, (None,) * 6)
        self.assertFalse(ok)
        self.assertTrue(any("視窗未設定" in l for l in lines))

    def test_default_window_passes_all_stages(self):
        for st in ("QUICK", "MID", "FULL"):
            moves, poses = pp.plan_pick_place(pp.stage_speeds(st))
            ok, lines, _ = pp.safety_check(moves, poses)
            self.assertTrue(ok, st + "\n" + "\n".join(lines))

    def test_tool_tilt_limit_refuses(self):
        moves, poses = pp.plan_pick_place([0.05])
        ok, lines, _ = pp.safety_check(moves, poses, *OPEN, tilt_max_deg=15.0)            # B 斜 19.9° > 15°
        self.assertFalse(ok)
        self.assertTrue(any(l.startswith("[FAIL] 工具和鉛直向下的最大夾角") for l in lines))
        ok, lines, _ = pp.safety_check(moves, poses, *OPEN, tilt_max_deg=None)             # 未設定一律中止
        self.assertFalse(ok)
        self.assertTrue(any("工具斜角上限未設定" in l for l in lines))

    def test_too_fast_refuses(self):
        moves, poses = pp.plan_pick_place([0.40])
        ok, _, _ = pp.safety_check(moves, poses, *OPEN)
        self.assertFalse(ok)


class Script(unittest.TestCase):
    def test_ascii_and_counts(self):
        moves, poses = pp.plan_pick_place([0.05, 0.12])
        txt = pp.build_urscript(moves, poses)
        self.assertTrue(txt.isascii())
        self.assertEqual(txt.count("movej("), 1 + 4)
        self.assertEqual(txt.count("movel("), 8)
        self.assertTrue(txt.startswith("def pick_place_ident_program():"))
        self.assertTrue(txt.rstrip().endswith("end"))


class Model(unittest.TestCase):
    def test_rigid_body_matches_sim(self):
        rng = np.random.default_rng(1)
        for _ in range(5):
            q, qd, qdd = rng.uniform(-2, 2, 6), rng.uniform(-0.3, 0.3, 6), rng.uniform(-1, 1, 6)
            a = am.rigid_body_torque(q, qd, qdd, sim.TOOL_KG)
            b = sim.rnea(q, qd, qdd) - sim.ROTOR * qdd
            self.assertLess(np.abs(a - b).max(), 1e-9)


class SimPickPlace(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        _, _, cls.path = spp.run([0.08, 0.20, 0.30], os.path.join(cls.tmp.name, "sim.csv"))
        cls.W = pp.transfer_windows()
        cls.D = ppf.load_csv(cls.path)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_transfer_recovers_friction(self):
        r = ppf.analyze_transfer(self.D, self.W)
        for j in range(6):                                              # 六軸都算得回來
            self.assertEqual((r[j]["n_pos"], r[j]["n_neg"]), (3, 3), f"J{j}")
            self.assertAlmostEqual(r[j]["B"] / sim.B_TRUE[j], 1.0, delta=0.01, msg=f"J{j} B")
            self.assertAlmostEqual(r[j]["Tc"] / sim.TC_TRUE[j], 1.0, delta=0.01, msg=f"J{j} Tc")

    def test_full_cycle_recovers(self):
        r = ppf.analyze_full_cycle(self.D, sim.TOOL_KG, step=3)
        for j in range(6):                                              # J4 現在也會動
            self.assertAlmostEqual(r[j]["B"] / sim.B_TRUE[j], 1.0, delta=0.02, msg=f"J{j} B")
            self.assertAlmostEqual(r[j]["Tc"] / sim.TC_TRUE[j], 1.0, delta=0.02, msg=f"J{j} Tc")
            self.assertAlmostEqual(r[j]["J_r"] / sim.ROTOR[j], 1.0, delta=0.1, msg=f"J{j} J_r")

    def test_run_check_ok(self):
        moves, poses = pp.plan_pick_place([0.08, 0.20, 0.30])
        ok, lines = ppf.run_check(self.D, moves, poses, self.W)
        self.assertTrue(ok, "\n".join(lines))
        self.assertEqual(sum(l.startswith("[OK] J") for l in lines), 6)

    def test_run_check_catches_wrong_pose_and_speed(self):
        moves, poses = pp.plan_pick_place([0.08, 0.20, 0.30])
        D = self.D.copy()
        D["actual_q_5"] = D["actual_q_5"] + math.radians(1.0)                  # 停留姿態差 1°
        D["target_qd_0"] = D["target_qd_0"] * 1.05                            # 定速段速度差 5%
        ok, lines = ppf.run_check(D, moves, poses, self.W)
        self.assertFalse(ok)
        self.assertTrue(any(l.startswith("[FAIL] J0 定速段") for l in lines))
        self.assertTrue(any("[FAIL] A 下方停留姿態" in l for l in lines))

    def _with_approach_from_six(self):
        """模擬資料前面接一段「從 SIX 等速 movej 到 A 上方」（12/10 QUICK 的情況：J2、J3 會整段掃過窗口）。"""
        import pandas as pd
        moves, poses = pp.plan_pick_place([0.08, 0.20, 0.30])
        q0, q1 = np.radians(pp.six.POSES["SIX"]["q_deg"]), np.radians(poses["A_up"])
        dq = q1 - q0
        v = 0.15 * dq / np.abs(dq).max()                                   # 帶頭軸 0.15 rad/s，六軸同時到
        n = int(np.abs(dq).max() / 0.15 / pp.DT)
        s = np.linspace(0.0, 1.0, n, endpoint=False)
        pre = pd.DataFrame({c: np.full(n, self.D[c].iloc[0]) for c in self.D.columns})
        pre["timestamp"] = self.D["timestamp"].iloc[0] - (n - np.arange(n)) * pp.DT
        for j in range(6):
            pre[f"actual_q_{j}"] = q0[j] + s * dq[j]
            pre[f"target_qd_{j}"] = v[j]
            pre[f"actual_qd_{j}"] = v[j]
        return pd.concat([pre, self.D], ignore_index=True), moves, poses, n

    def test_approach_from_six_is_not_a_transfer(self):
        D, moves, poses, n = self._with_approach_from_six()
        # 前提：這段真的會被當成定速段（沒剪的話 J2、J3 會多一段）
        for j in (2, 3):
            self.assertEqual(len(ppf.plateau_segments(D, j, self.W[j])),
                             len(ppf.plateau_segments(self.D, j, self.W[j])) + 1, f"J{j}")
        D2, cut = ppf.trim_approach(D, poses)
        self.assertEqual(cut, n)
        self.assertEqual(len(D2), len(self.D))
        ok, lines = ppf.run_check(D, moves, poses, self.W)               # run_check 自己會剪
        self.assertTrue(ok, "\n".join(lines))
        r = ppf.analyze_transfer(D2, self.W)
        for j in range(6):
            self.assertEqual((r[j]["n_pos"], r[j]["n_neg"]), (3, 3), f"J{j}")

    def test_trim_approach_noop_when_starting_at_a(self):
        moves, poses = pp.plan_pick_place([0.08, 0.20, 0.30])
        D2, cut = ppf.trim_approach(self.D, poses)
        self.assertEqual(cut, 0)
        self.assertIs(D2, self.D)

    def test_friction_levels_recover_friction(self):
        """各速度檔 τ_f = (τ₊ − τ₋)/2：重力、離心力相減抵銷，等於模擬的 B·|qd| + Tc（不經過回歸）。"""
        r = ppf.analyze_transfer(self.D, self.W)
        for j in range(6):
            lv = r[j]["levels"]
            self.assertEqual(len(lv), 3, f"J{j}")
            self.assertEqual([x["speed"] for x in lv], sorted(x["speed"] for x in lv))
            for x in lv:
                want = sim.B_TRUE[j] * x["speed"] + sim.TC_TRUE[j]
                self.assertAlmostEqual(x["tauf"] / want, 1.0, delta=0.01, msg=f"J{j} {x['v']:.3f}")
                self.assertEqual(x["n"], 1)
                self.assertTrue(math.isnan(x["se"]))                      # 只有 1 對：沒有標準誤

    def test_friction_levels_pairing(self):
        """同一檔依時間配對；目標速度相對差 < 1% 算同一檔；只有一個方向的檔不列。"""
        seg = lambda v, tau, t0: dict(v=v, d=1 if v > 0 else -1, qd_mean=v, tau_mean=tau, n=50, t0=t0)
        segs = [seg(0.10, 5.0, 0.0), seg(-0.10, -3.0, 1.0),               # τ_f = 4.0（重力 +1.0 抵銷）
                seg(0.1005, 5.4, 10.0), seg(-0.1005, -2.6, 11.0),          # τ_f = 4.0（重力 +1.4）
                seg(0.20, 6.0, 2.0)]                                       # 只有正轉：不列
        lv = ppf.friction_levels(segs)
        self.assertEqual(len(lv), 1)
        self.assertAlmostEqual(lv[0]["tauf"], 4.0)
        self.assertEqual(lv[0]["n"], 2)
        self.assertAlmostEqual(lv[0]["se"], 0.0)
        self.assertAlmostEqual(lv[0]["speed"], 0.10025)
        self.assertEqual(ppf.friction_levels([]), [])
        swapped = [seg(0.10, 5.0, 10.0), seg(-0.10, -3.0, 1.0), seg(0.10, 7.0, 0.0), seg(-0.10, -5.0, 11.0)]
        self.assertAlmostEqual(ppf.friction_levels(swapped)[0]["se"], 0.0)  # 依時間配對：(7+3)/2、(5+5)/2

    def test_friction_levels_pairing_missing_segment(self):
        """
        同一檔升速、降速各跑一次（相隔幾分鐘），兩次之間兩個方向一起變的電流（共模）不同：少了一段時，
        剩下的要配同一循環相鄰的那段，不能跨到另一次（依序第 k 配第 k 會配錯）；相隔太久的不配。
        """
        seg = lambda v, tau, t0: dict(v=v, d=1 if v > 0 else -1, qd_mean=v, tau_mean=tau, n=50, t0=t0)
        full = [seg(0.10, 5.0, 0.0), seg(-0.10, -3.0, 20.0),               # 第一次：共模 +1.0、τ_f = 4.0
                seg(0.10, 5.4, 300.0), seg(-0.10, -2.6, 320.0)]            # 第二次（5 分鐘後）：共模 +1.4、τ_f = 4.0
        lv = ppf.friction_levels(full)
        self.assertEqual(lv[0]["n"], 2)
        self.assertAlmostEqual(lv[0]["tauf"], 4.0)
        self.assertAlmostEqual(lv[0]["spread"], 0.0)
        for drop in range(4):                                              # 少任何一段：剩下那對仍是 4.0
            with self.subTest(drop=drop):
                lv = ppf.friction_levels([s for i, s in enumerate(full) if i != drop])
                self.assertEqual(lv[0]["n"], 1)
                self.assertAlmostEqual(lv[0]["tauf"], 4.0)
                self.assertTrue(math.isnan(lv[0]["se"]))
        rev = [seg(-0.10, -3.0, 0.0), seg(0.10, 5.0, 20.0),                # 去程是反轉的軸：反轉段在前
               seg(-0.10, -2.6, 45.0), seg(0.10, 5.4, 65.0)]
        lv = ppf.friction_levels(rev)
        self.assertEqual(lv[0]["n"], 2)
        self.assertAlmostEqual(lv[0]["tauf"], 4.0)
        self.assertAlmostEqual(lv[0]["spread"], 0.0)
        self.assertEqual(ppf.friction_levels([seg(0.10, 5.0, 0.0), seg(-0.10, -2.6, 320.0)]), [])   # 相隔 320 s：不配

    def test_summary_level_format(self):
        """各速度檔印目標速度；2 對印兩對的差（不印 ±，免得 ±0.000 看起來很準）；3 對以上印 ±；比別檔少的標對數。"""
        lv = [dict(v=0.0096, speed=0.0113, tauf=1.510, se=0.0, spread=0.0, n=2),
              dict(v=0.064, speed=0.065, tauf=1.755, se=0.004, spread=0.008, n=2),
              dict(v=0.096, speed=0.097, tauf=1.861, se=float("nan"), spread=0.0, n=1)]
        r0 = dict(Tc=1.0, sd_Tc=0.01, H=0.0, B=2.0, sd_B=0.1, n_pos=6, n_neg=6, v_range=(0.0096, 0.096), levels=lv)
        win = [(0.0, 10.0)] + [None] * 5
        lines = ppf.summary_lines({0: r0}, {}, win)
        row = [l for l in lines[lines.index("") + 1:] if l.startswith("J0")][0]
        self.assertIn("0.010: 1.510（差 0.000）", row)                    # 目標速度 0.0096（不是 actual_qd 的 0.011）
        self.assertIn("0.064: 1.755（差 0.008）", row)
        self.assertIn("0.096: 1.861（只有 1 對）", row)
        self.assertNotIn("±", row)
        lines = ppf.summary_lines({0: dict(r0, levels=[dict(v=0.05, speed=0.05, tauf=2.0, se=0.01, spread=0.03, n=3)])},
                                  {}, win)
        self.assertIn("0.050: 2.000±0.010", [l for l in lines[lines.index("") + 1:] if l.startswith("J0")][0])

    def test_summary(self):
        """表格六軸都列 Tc、B 只列 J0（其他軸「—」，放在參考一行）；下面每軸一行各速度的 τ_f。"""
        self.assertEqual(ppf.B_JOINTS, (0,))
        lines = ppf.summary_lines(ppf.analyze_transfer(self.D, self.W), {}, self.W)
        cut = lines.index("")
        table, rest = lines[:cut], lines[cut + 1:]
        for j in range(6):
            row = [l for l in table if l.startswith(f"J{j}")]
            self.assertEqual(len(row), 1)
            self.assertNotIn("沒有定速窗口", row[0])
            self.assertEqual("—" in row[0], j != 0)
            lv = [l for l in rest if l.startswith(f"J{j}")]
            self.assertEqual(len(lv), 1)
            self.assertEqual(lv[0].count(":"), 3)                           # 三個速度檔
        ref = [l for l in table if l.startswith("B 只列 J0")]
        self.assertEqual(len(ref), 1)
        self.assertIn("J5 ", ref[0])
        self.assertIn("摩擦力矩 τ_f", rest[0])


if __name__ == "__main__":
    unittest.main()
