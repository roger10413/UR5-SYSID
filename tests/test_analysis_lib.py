# -*- coding: utf-8 -*-
"""
analysis/lib（從上機程式拆出來的分析函式）與 analysis/analyze_run.py 的離線測試。
執行：python -m unittest tests.test_analysis_lib -v

1. 常數一致：lib 裡和上機程式重複的實驗設定（姿態 SIX、速度檔、窗口、調變條件、DH、判定軸、V_MIN_PLATEAU）逐一比對。
2. 分界：lib 不 import 上機程式；上機程式不再有分析函式（六軸、取放只剩動作檢查，暖機只剩每批判定）。
3. 結果相同：lib 的定速回歸和單軸程式 ur5_j3_const_velocity_ident 的同名函式在同一份模擬資料上完全相同；
   FK、法蘭位置和上機程式（安全檢查用的那一份）相同。
4. plan.json：上機程式存的規劃讀回來，動作檢查結果和記憶體裡的規劃相同。
5. analyze_run.py：模擬的六軸定速、取放（有 plan.json）、暖機資料夾（12/10 前看 B30 的與 12/14 起看溫度的）都分析得出來，
   暖機的溫度停止條件重播用資料夾裡存的設定；結果寫進 data/analysis/run_summary_*。
"""

import glob
import io
import json
import os
import re
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIB = os.path.join(ROOT, "analysis", "lib")
sys.path.insert(0, os.path.join(ROOT, "robot"))
sys.path.insert(0, os.path.join(ROOT, "analysis", "six_axis"))
sys.path.insert(0, os.path.join(ROOT, "analysis"))
sys.path.insert(0, LIB)

# 上機程式只 import 取常數與規劃函式，不呼叫 main()、不連線
import ur5_six_axis_ident as six                     # noqa: E402
import ur5_six_axis_warmup as wu                     # noqa: E402
import ur5_pick_place_ident as pp                    # noqa: E402
import ur5_j3_const_velocity_ident as cv             # noqa: E402
import arm_model as am                               # noqa: E402
import constvel_fit as cf                            # noqa: E402
import velmod_fit as vf                              # noqa: E402
import warmup_fit as wf                              # noqa: E402
import pick_place_fit as ppf                         # noqa: E402
import sim_six_axis as sim                           # noqa: E402
import sim_pick_place as spp                         # noqa: E402
import analyze_run as ar                             # noqa: E402

def read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


LIB_MODULES = ("arm_model", "constvel_fit", "velmod_fit", "warmup_fit", "pick_place_fit")


class SameConstants(unittest.TestCase):
    def test_six_axis(self):
        self.assertEqual(cf.GEAR_RATIO, six.GEAR_RATIO)
        self.assertEqual(cf.SAMPLE_HZ, six.SAMPLE_HZ)
        self.assertEqual(cf.DT, six.DT)
        self.assertEqual(tuple(cf.SIX_POSE_DEG), tuple(six.POSES["SIX"]["q_deg"]))
        self.assertEqual(list(cf.SPEED_LEVELS), list(six.SPEED_LEVELS))
        self.assertEqual(cf.N_MOTOR_REVS_WINDOW, six.N_MOTOR_REVS_WINDOW)
        self.assertEqual(cf.window_bounds(cf.SIX_POSE_DEG), six.window_bounds(six.POSES["SIX"]["q_deg"]))
        self.assertEqual(cf.KT_OUT, cv.KT_OUT)            # combine_directions 的預設值（單軸程式同一個）

    def test_velmod_conditions(self):
        for name in ("TIERS", "FREQ_OFFSET", "V_CRUISE", "AMP"):
            self.assertEqual(getattr(vf, name), getattr(six, name), name)
        for j in range(6):
            self.assertEqual(vf.joint_conditions(j), six.joint_conditions(j), f"J{j}")

    def test_warmup_and_pick(self):
        self.assertEqual(tuple(wf.CONVERGE_JOINTS), tuple(wu.CONVERGE_JOINTS))
        self.assertIs(wu.compensate, wf.compensate)       # B30 的定義只有一份
        self.assertEqual(wu.B_TEMP_COEF, wf.B_TEMP_COEF)
        self.assertIs(wu.temperature_settled, wf.temperature_settled)   # 暖機完成的判定只有一份
        self.assertIs(wu.b30_spread, wf.b30_spread)
        # 分析端重播用的預設值 = 上機程式的設定
        self.assertEqual(wf.WARM_MIN_BLOCKS, wu.MIN_BLOCKS)
        self.assertEqual(wf.RATE_BLOCKS, wu.N_RATE_BLOCKS)
        self.assertEqual(wf.RATE_MAX, wu.TEMP_RATE_MAX)
        self.assertEqual(wf.WARM_MIN_SEG, 2 * len(wu.BLOCK_SPEEDS))
        self.assertEqual(ppf.V_MIN_PLATEAU, pp.V_MIN_PLATEAU)

    def test_dh(self):
        for name in ("DH_D", "DH_A", "DH_ALPHA"):
            self.assertEqual(getattr(am, name), getattr(cv, name), name)


class Boundaries(unittest.TestCase):
    def test_lib_does_not_import_robot(self):
        for m in LIB_MODULES:
            src = read(os.path.join(LIB, m + ".py"))
            self.assertIsNone(re.search(r"^\s*(import|from)\s+ur5_", src, re.M), m)
            self.assertNotIn('"robot"', src, m)

    def test_robot_has_no_offline_analysis(self):
        for mod, names in ((six, ("analyze_constvel", "analyze_velmod", "gravity_torque", "gravity_compensated_csv",
                                  "summary_lines", "K_AXIS", "KT_OUT", "LINK_M")),
                           (pp, ("analyze_transfer", "analyze_full_cycle", "rigid_body_torque", "summary_lines",
                                 "plateau_segments", "K_AXIS", "FULL_CYCLE_VMIN")),
                           (wu, ("fit_temp_coef", "temp_coef_report", "K_CHECK_TOL",
                                 "is_converged", "stable_limits", "B_STABLE_FRAC"))):     # 12/14 起不看 B30 判定
            for n in names:
                self.assertFalse(hasattr(mod, n), f"{mod.__name__}.{n} 應該只在 analysis/lib")
        # 取放跑完只做動作檢查：用的是 lib 那一份
        self.assertIs(pp.run_check, ppf.run_check)
        self.assertIs(pp.trim_approach, ppf.trim_approach)
        for f in ("ur5_six_axis_ident.py", "ur5_pick_place_ident.py", "ur5_six_axis_warmup.py"):
            src = read(os.path.join(ROOT, "robot", f))
            self.assertIsNone(re.search(r"^def (analyze_|summary_lines|fit_temp_coef|temp_coef_report)", src, re.M), f)


class SameResults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        q0 = list(six.POSES["SIX"]["q_deg"])
        segs = six.plan_constvel([0.02, 0.05, 0.12, 0.20], q0)
        T, Q, QD, QDD = sim.trajectory(segs, "CONSTVEL", q0)
        cls.path = os.path.join(cls.tmp.name, "six.csv")
        sim.write_csv(cls.path, T, Q, QD, QDD, noise_a=0.01)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_constvel_fit_same_as_single_axis(self):
        win = cf.window_bounds(cf.SIX_POSE_DEG)
        sp = [0.02, 0.05, 0.12, 0.20]
        for j in range(6):
            lo, hi = win[j]
            r = {d: cf._quiet(cf.analyze_angle_window, self.path, j, cf.KT_OUT, d, sp, lo, hi) for d in (+1, -1)}
            s = {d: cf._quiet(cv.analyze_angle_window, self.path, j, cf.KT_OUT, d, sp, lo, hi) for d in (+1, -1)}
            for d in (+1, -1):
                for k in ("B", "C", "sd_B", "sd_C", "slope_tau"):
                    self.assertEqual(r[d][k], s[d][k], f"J{j} {d} {k}")
            a = cf._quiet(cf.combine_directions, r[+1], r[-1])
            b = cf._quiet(cv.combine_directions, s[+1], s[-1])
            for k in ("B", "Tc", "H", "sd_B", "sd_Tc"):
                self.assertEqual(a[k], b[k], f"J{j} {k}")

    def test_kinematics_same_as_robot(self):
        rng = np.random.default_rng(3)
        for _ in range(10):
            q = rng.uniform(-3, 3, 6)
            np.testing.assert_array_equal(am.fk_frames(q)[6], six.fk_frames(q)[6])
            qd = np.degrees(q)
            np.testing.assert_array_equal(am.flange_pos(qd), pp.flange_pos(qd))


def _six_run(folder, speeds=(0.05, 0.12, 0.20)):
    os.makedirs(folder)
    q0 = list(six.POSES["SIX"]["q_deg"])
    T, Q, QD, QDD = sim.trajectory(six.plan_constvel(list(speeds), q0), "CONSTVEL", q0)
    path = os.path.join(folder, os.path.basename(folder) + ".csv")
    sim.write_csv(path, T, Q, QD, QDD, noise_a=0.0)
    return path


class PlanJsonAndAnalyzeRun(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.data = os.path.join(cls.tmp.name, "data_0101")
        speeds = [0.08, 0.20, 0.30]
        cls.pick = os.path.join(cls.data, "PICK", "pick_place_p130_full_20990101_100000")
        os.makedirs(cls.pick)
        cls.moves, cls.poses, cls.csv = spp.run(speeds, os.path.join(cls.pick, os.path.basename(cls.pick) + ".csv"))
        cls.W = pp.transfer_windows()
        with open(os.path.join(cls.pick, "plan.json"), "w", encoding="utf-8") as fh:
            fh.write(pp.plan_json(cls.moves, cls.poses, cls.W))
        cls.six_csv = _six_run(os.path.join(cls.data, "SIX", "six_constvel_six_p130_full_20990101_090000"))
        wd = os.path.join(cls.data, "WARMUP", "six_warmup_full_20990101_080000")
        os.makedirs(wd)
        hist = [dict(block=k + 1, t_min=2.3 * (k + 1), B=[26.0 * (1 + wf.B_TEMP_COEF[j] * (t - 30)) for j in range(6)],
                     B30=[26.0] * 6, T=[t] * 6, sd_B=[0.3] * 6) for k, t in enumerate((27.0, 28.0, 29.0, 30.0))]
        with open(os.path.join(wd, "warmup_history.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(result="暖機完成", history=hist), fh, ensure_ascii=False)
        # 12/14 起的紀錄：存了停止條件的設定（這裡故意存 min_blocks = 5，檢查分析端用的是存檔的設定）
        wd3 = os.path.join(cls.data, "WARMUP", "six_warmup_full_20990101_070000")
        os.makedirs(wd3)
        temps = (29.0, 29.6, 29.9, 29.95, 29.98, 30.0, 30.01)
        hist3 = [dict(block=k + 1, t_min=7.0 / 3.0 * (k + 1), B=[26.0] * 6, B30=[26.0] * 6, T=[t] * 6, sd_B=[0.3] * 6,
                      n_seg=[20] * 6) for k, t in enumerate(temps)]
        with open(os.path.join(wd3, "warmup_history.json"), "w", encoding="utf-8") as fh:
            json.dump(dict(result="暖機完成", stop_rule="temperature", min_blocks=5, n_rate_blocks=3, temp_rate_max=0.3,
                           converge_joints=[0, 1, 2], min_seg=20, history=hist3), fh, ensure_ascii=False)
        with redirect_stdout(io.StringIO()) as cls.out:
            cls.rc = ar.main([cls.data])
        cls.res = {os.path.basename(p)[:-4]: read(p)
                   for p in glob.glob(os.path.join(cls.data, "analysis", "run_summary_*", "*.txt"))}

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_plan_json_roundtrip(self):
        with open(os.path.join(self.pick, "plan.json"), encoding="utf-8") as fh:
            p = json.load(fh)
        D = ppf.load_csv(self.csv)
        self.assertEqual(ppf.run_check(D, p["moves"], p["poses"], p["windows"]),
                         ppf.run_check(D, self.moves, self.poses, self.W))
        self.assertEqual(p["test_stage"], pp.TEST_STAGE)

    def test_all_runs_analyzed(self):
        self.assertEqual(self.rc, 0, self.out.getvalue())
        self.assertEqual(set(self.res), {"pick_place_p130_full_20990101_100000", "six_constvel_six_p130_full_20990101_090000",
                                         "six_warmup_full_20990101_080000", "six_warmup_full_20990101_070000"})

    def test_six_constvel_summary(self):
        want = cf.summary_lines("CONSTVEL", cf.analyze_constvel(self.six_csv))
        self.assertEqual(self.res["six_constvel_six_p130_full_20990101_090000"].splitlines(), want)

    def test_pick_summary_uses_plan_json(self):
        txt = self.res["pick_place_p130_full_20990101_100000"]
        self.assertIn("規劃：plan.json", txt)
        self.assertIn("動作檢查（全部 OK）", txt)
        self.assertIn("全週期回歸", txt)                       # FULL 才做
        self.assertNotIn("段數不足", txt)

    def test_warmup_k_report(self):
        txt = self.res["six_warmup_full_20990101_080000"]
        self.assertIn("結果：暖機完成（4 批）", txt)
        # 照 B_TEMP_COEF 造的資料：斜率除以各批平均 B（不是 30 °C 的 B），所以 J0 回來是 −3.1，在容許差 1 %/°C 內
        self.assertIn("J0: 當天 -3.1", txt)
        self.assertEqual(txt.count("→ OK"), 3)
        # 舊紀錄（看 B30）：用 12/14 起的溫度條件重播。每 2.3 分升 1 °C → 速率 +4.35 °C/10 分，不會判定完成
        self.assertIn("dT0", txt)
        self.assertIn("+4.35", txt)
        self.assertIn("12/14 起的停止條件重播", txt)
        self.assertIn("這 4 批內不會判定完成（最後一批：未滿最少批數 6）", txt)

    def test_warmup_temperature_rule_uses_saved_settings(self):
        txt = self.res["six_warmup_full_20990101_070000"]
        self.assertIn("這次上機用的設定", txt)
        self.assertIn("至少 5 批", txt)
        # 第 5 批：最近 3 批 29.9、29.95、29.98 → (29.98 − 29.9) / (2 × 7/3 分) × 10 = +0.17 °C/10 分 < 0.3
        self.assertIn("第 5 批（11.7 分）判定完成", txt)
        self.assertIn("+0.17", txt)

    def test_pick_without_plan_needs_same_script(self):
        d = os.path.join(self.tmp.name, "old", "pick_place_p130_quick_20990101_110000")
        os.makedirs(d)
        moves, poses = pp.plan_pick_place(pp.stage_speeds("QUICK"))
        with open(os.path.join(d, "program.script"), "w", encoding="utf-8") as fh:
            fh.write(pp.build_urscript(moves, poses))
        m, p, w, src = ar.pick_plan(d)
        self.assertEqual((m, p, w), (moves, poses, pp.transfer_windows()))
        self.assertIn("program.script 相同", src)
        with open(os.path.join(d, "program.script"), "w", encoding="utf-8") as fh:
            fh.write("def other():\nend\n")
        with self.assertRaises(ValueError):
            ar.pick_plan(d)

    def test_helpers(self):
        self.assertEqual(ar.payload_kg("six_velmod_six_p130_full_20261126_092018"), 1.30)
        self.assertIsNone(ar.payload_kg("six_warmup_full_20261210_141915"))
        self.assertEqual(ar.stage_of("pick_place_p130_quick_20261210_111401"), "QUICK")
        self.assertEqual(ar.kind_of("six_warmup_quick_x"), "six_warmup")
        self.assertIsNone(ar.kind_of("health_20261210"))


if __name__ == "__main__":
    unittest.main()
