# -*- coding: utf-8 -*-
"""
健康指標流程（analysis/health/health_index.py）的離線測試：不連線、不動手臂，只讀寫暫存資料夾。
執行：python -m unittest tests.test_health_index -v

1. 指標：剛體模擬（已知線性摩擦 B·qd + Tc·sign(qd)）的六軸定速 → B、Tc 和 analyze_constvel 相同且等於真值；
   τ02 = Tc + 0.02·B（重力、科氏力在正反相減時消掉）；摩擦曲線每一檔都等於 Tc + B·v。
2. 溫度換算：X30 公式；k = 0 原樣；k ≠ 0 但溫度讀不到 → NaN；溫度欄 0 °C、空白、None 都當成讀不到。
3. 係數一致：B 的 J0～J2 和暖機程式 B_TEMP_COEF 相同；TEMP_MIN_VALID_C 相同；FIT_SPEEDS = 暖機的速度。
4. 哪幾次算數：暖機完成後 ✓、達最長時間 ✓、當天已動 30 分鐘 ✓、冷機 ✗、暖機停止 ✗、health_notes 排除 ✗、段數不足 ✗；
   12/14 起只看最近一次暖機（上午完成、下午中止 ✗）、暖機後中間隔太久 ✗（午休）、從暖機結束算起、
   當天有暖機紀錄就不用舊規則；analysis 底下的分析輸出不算上機紀錄；暖機結束時間 = 開始 + 最後一批 t_min。
5. 基準與 MDC：t 表；基準 ≥ 3 天用跨天標準差；< 3 天用同日重複估下限；基準以後超出 MDC 才標記。
6. 端對端（假的資料根目錄，兩天、四次）：輸出資料夾與各檔；第二次用快取不重算；CSV 改了會重算；
   health_notes 的 robot 讓不同手臂分開算；格式錯的 health_notes 直接報錯。
"""

import csv
import copy
import hashlib
import io
import json
import math
import os
import shutil
import sys
import tempfile
import unittest
import contextlib
import importlib.util
from datetime import date, datetime, timedelta
from unittest import mock

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "robot"))
sys.path.insert(0, os.path.join(ROOT, "analysis", "six_axis"))
sys.path.insert(0, os.path.join(ROOT, "analysis", "health"))

import numpy as np
import pandas as pd
import ur5_six_axis_ident as six
import ur5_six_axis_warmup as wu
sys.path.insert(0, os.path.join(ROOT, "analysis", "lib"))
import constvel_fit as cf  # noqa: E402
import warmup_fit as wf  # noqa: E402
import sim_six_axis as sim
import health_index as hi

Q0 = list(six.POSES["SIX"]["q_deg"])
# 健康檢查的速度：0.02（τ02）+ 0.05～0.20 先升後降；0.02 也走兩趟 → 每個方向 12 段，比 FULL 短很多
SPEEDS = [0.02, 0.05, 0.08, 0.12, 0.16, 0.20, 0.20, 0.16, 0.12, 0.08, 0.05, 0.02]
HAS_MPL = importlib.util.find_spec("matplotlib") is not None


def make_base_csv(path):
    segs = six.plan_constvel(SPEEDS, Q0)
    T, Q, QD, QDD = sim.trajectory(segs, "CONSTVEL", Q0)
    sim.write_csv(path, T, Q, QD, QDD, noise_a=0.0)


def variant(src, dst, temp=None, scale=1.0, temp_col=None):
    """複製一份模擬 CSV：溫度改成 temp（或整欄換成 temp_col 字串），電流乘 scale（摩擦、重力一起放大）。"""
    df = pd.read_csv(src)
    for j in range(6):
        if temp is not None:
            df[f"joint_temp_{j}"] = temp
        if temp_col is not None:
            df[f"joint_temp_{j}"] = temp_col
        df[f"actual_current_{j}"] = df[f"actual_current_{j}"] * scale
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    df.to_csv(dst, index=False)
    return dst


_REAL_INDICATORS = hi.run_indicators
_MEMO = {}
_SHARED = {}


def memo_indicators(path, *a, **k):
    """同樣內容的 CSV 只算一次（端對端測試每個 setUp 都複製同幾份檔案）；回傳深拷貝，避免測試互相改到。"""
    with open(path, "rb") as fh:
        key = hashlib.md5(fh.read()).hexdigest()
    if key not in _MEMO:
        _MEMO[key] = _REAL_INDICATORS(path, *a, **k)
    return copy.deepcopy(_MEMO[key])


def setUpModule():
    _SHARED["tmp"] = tempfile.TemporaryDirectory()
    _SHARED["base"] = os.path.join(_SHARED["tmp"].name, "base.csv")
    make_base_csv(_SHARED["base"])
    _SHARED["raw"] = memo_indicators(_SHARED["base"])


def tearDownModule():
    _SHARED["tmp"].cleanup()


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.base, cls.raw = _SHARED["base"], _SHARED["raw"]

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()


class Indicators(Base):
    def test_recovers_friction(self):
        ref = cf.analyze_constvel(self.base, speeds=list(hi.FIT_SPEEDS))
        for j in range(6):
            r = self.raw[j]
            self.assertEqual((r["n_fit_pos"], r["n_fit_neg"]), (hi.MIN_FIT_SEG, hi.MIN_FIT_SEG), f"J{j} 段數")
            self.assertAlmostEqual(r["B"], ref[j]["B"], places=9, msg=f"J{j} B 要和 analyze_constvel 相同")
            self.assertAlmostEqual(r["Tc"], ref[j]["Tc"], places=9, msg=f"J{j} Tc 要和 analyze_constvel 相同")
            self.assertAlmostEqual(r["B"] / sim.B_TRUE[j], 1.0, delta=0.01, msg=f"J{j} B")
            self.assertAlmostEqual(r["Tc"] / sim.TC_TRUE[j], 1.0, delta=0.01, msg=f"J{j} Tc")
            tau02 = sim.TC_TRUE[j] + 0.02 * sim.B_TRUE[j]
            self.assertAlmostEqual(r["tau02"] / tau02, 1.0, delta=0.005, msg=f"J{j} τ02")
            self.assertEqual(r["n_tau02"], 2, f"J{j} 0.02 有升、降兩對")
            tau20 = sim.TC_TRUE[j] + 0.20 * sim.B_TRUE[j]
            self.assertAlmostEqual(r["tau20"] / tau20, 1.0, delta=0.005, msg=f"J{j} τ20")
            self.assertEqual(r["n_tau20"], 2, f"J{j} 0.20 有升、降兩對")
            self.assertEqual(r["tau20"], r["curve"][hi.HIGH_SPEED][0], f"J{j} τ20 就是摩擦曲線 0.20 那一點")
            self.assertAlmostEqual(r["T_fit"], 30.0)
            self.assertAlmostEqual(r["T_low"], 30.0)
            self.assertAlmostEqual(r["T_high"], 30.0)

    def test_curve_matches_linear_model(self):
        for j in range(6):
            for v in hi.CURVE_SPEEDS:
                m, se = self.raw[j]["curve"][v]
                if v in SPEEDS:
                    self.assertAlmostEqual(m / (sim.TC_TRUE[j] + sim.B_TRUE[j] * v), 1.0, delta=0.005, msg=f"J{j} v={v}")
                else:                                    # 這次沒有跑的速度（0.005、0.01、0.03）→ NaN，不是 0
                    self.assertTrue(math.isnan(m), f"J{j} v={v} 沒有資料應為 NaN")

    def test_segments_match_analyze_angle_window(self):
        """τ_f 用的定速段和 B、Tc 回歸用的段（analyze_angle_window）完全相同：同樣的樣本、同樣的平均力矩。"""
        arr = hi.load_arrays(self.base)
        win = six.window_bounds(Q0)
        for j in range(6):
            lo, up = win[j]
            mine = hi.plateau_segments(arr, j, list(hi.FIT_SPEEDS), lo, up, cf.K_AXIS[j])
            for d in (+1, -1):
                ref = cf._quiet(cf.analyze_angle_window, self.base, j, cf.KT_OUT, d, list(hi.FIT_SPEEDS), lo, up)
                got = sorted([g for g in mine if g["d"] == d], key=lambda g: g["t0"])
                self.assertEqual(len(got), len(ref["segments"]), f"J{j} d={d}")
                for g, r in zip(got, ref["segments"]):
                    np.testing.assert_array_equal(g["idx"], r["idx"])
                    self.assertAlmostEqual(g["tau"], r["tau_mean"] * cf.K_AXIS[j] / cf.KT_OUT, places=9)

    def test_single_speed_does_not_crash(self):
        """只有一個速度的兩趟（例如中途停止）：回歸無解 → B、Tc 是 NaN，不當掉；τ_f 照算。"""
        p = os.path.join(self.tmp.name, "single.csv")
        segs = six.plan_constvel([0.05, 0.05], Q0)
        T, Q, QD, QDD = sim.trajectory(segs, "CONSTVEL", Q0)
        sim.write_csv(p, T, Q, QD, QDD, noise_a=0.0)
        raw = hi.run_indicators(p)
        for j in range(6):
            self.assertEqual((raw[j]["n_fit_pos"], raw[j]["n_fit_neg"]), (2, 2))
            self.assertTrue(math.isnan(raw[j]["B"]) and math.isnan(raw[j]["Tc"]))
            self.assertTrue(math.isnan(raw[j]["tau02"]))
            m, _ = raw[j]["curve"][0.05]
            self.assertAlmostEqual(m / (sim.TC_TRUE[j] + 0.05 * sim.B_TRUE[j]), 1.0, delta=0.005)

    def test_pair_friction(self):
        segs = [dict(v=0.02, d=+1, t0=0, tau=10.0, idx=np.array([0])), dict(v=0.02, d=-1, t0=1, tau=-6.0, idx=np.array([1])),
                dict(v=0.02, d=+1, t0=5, tau=10.4, idx=np.array([2])), dict(v=0.02, d=-1, t0=6, tau=-6.0, idx=np.array([3])),
                dict(v=0.05, d=+1, t0=9, tau=99.0, idx=np.array([4]))]
        m, se, n, idx = hi.pair_friction(segs, 0.02)
        self.assertEqual(n, 2)
        self.assertAlmostEqual(m, (8.0 + 8.2) / 2)
        self.assertAlmostEqual(se, 0.1)                 # 兩對差 0.2 → 標準誤 = 半差
        self.assertEqual(sorted(idx.tolist()), [0, 1, 2, 3])
        m, se, n, _ = hi.pair_friction(segs, 0.05)      # 只有正轉 → 沒有配對
        self.assertEqual(n, 0)
        self.assertTrue(math.isnan(m))

    def test_scaled_current_scales_indicators(self):
        p = variant(self.base, os.path.join(self.tmp.name, "x103.csv"), scale=1.03)
        raw = hi.run_indicators(p)
        for j in range(6):
            for k in hi.HIS:
                self.assertAlmostEqual(raw[j][k] / self.raw[j][k], 1.03, places=6, msg=f"J{j} {k}")


class Temperature(Base):
    def test_compensate(self):
        self.assertAlmostEqual(hi.compensate(10.0, 32.0, -0.05), 10.0 / 0.9)
        self.assertEqual(hi.compensate(10.0, float("nan"), 0.0), 10.0)       # k = 0 原樣
        self.assertTrue(math.isnan(hi.compensate(10.0, float("nan"), -0.03)))  # 溫度讀不到 → NaN
        self.assertTrue(math.isnan(hi.compensate(10.0, 60.0, -0.05)))          # 分母 ≤ 0.1
        self.assertTrue(math.isnan(hi.compensate(float("nan"), 30.0, -0.03)))

    def test_hot_run_compensates_back(self):
        """溫度 +2 °C 時，B30 = B / (1 + k·2)；k = 0 的指標不變。"""
        p = variant(self.base, os.path.join(self.tmp.name, "t32.csv"), temp=32.0)
        raw = hi.run_indicators(p)
        for j in range(6):
            c = hi.compensated(raw[j], j)
            for k in hi.HIS:
                self.assertAlmostEqual(c[f"{k}_30"], raw[j][k] / (1 + hi.TEMP_COEF[k][j] * 2.0), places=9)

    def test_unreadable_temperature(self):
        for name, col in (("zero", 0.0), ("blank", ""), ("none", "None")):
            p = variant(self.base, os.path.join(self.tmp.name, f"t_{name}.csv"), temp_col=col)
            raw = hi.run_indicators(p)
            for j in range(6):
                self.assertTrue(all(math.isnan(raw[j][t]) for t in ("T_fit", "T_low", "T_high")), f"{name} J{j}")
                c = hi.compensated(raw[j], j)
                for k in hi.HIS:
                    if hi.TEMP_COEF[k][j]:
                        self.assertTrue(math.isnan(c[f"{k}_30"]), f"{name} J{j} {k}：讀不到溫度不能換算")
                    else:
                        self.assertAlmostEqual(c[f"{k}_30"], raw[j][k])

    def test_consistent_with_warmup(self):
        self.assertEqual(tuple(hi.TEMP_COEF["B"][:3]), tuple(wf.B_TEMP_COEF[:3]))
        self.assertEqual(hi.TEMP_MIN_VALID_C, wu.TEMP_MIN_VALID_C)
        self.assertEqual(hi.T_REF_C, wf.T_REF_C)
        self.assertEqual(sorted(set(wu.BLOCK_SPEEDS)), list(hi.FIT_SPEEDS))
        self.assertIn(hi.LOW_SPEED, six.SPEED_LEVELS)
        self.assertIn(hi.HIGH_SPEED, six.SPEED_LEVELS)
        self.assertEqual(hi.HIGH_SPEED, max(hi.FIT_SPEEDS))      # τ20 用的是 B、Tc 回歸速度的最高檔
        self.assertEqual(hi.MIN_FIT_SEG, 2 * len(hi.FIT_SPEEDS))
        for k in hi.HIS:
            self.assertEqual(len(hi.TEMP_COEF[k]), 6)

    def test_hi_v2_definition(self):
        """hi-v2：τ02、Tc 六軸判定；B30 只判 J0～J2（手腕照樣鑑別、記錄）；τ20 只判手腕 J3～J5。"""
        self.assertEqual(hi.HI_VERSION, "hi-v2")
        self.assertEqual(hi.HIS, ("tau02", "Tc", "B", "tau20"))
        self.assertEqual(hi.JUDGE["tau02"], tuple(range(6)))
        self.assertEqual(hi.JUDGE["Tc"], tuple(range(6)))
        self.assertEqual(hi.JUDGE["B"], (0, 1, 2))
        self.assertEqual(hi.JUDGE["tau20"], (3, 4, 5))
        for k in hi.HIS:
            self.assertIn(hi.T_KEY[k], hi.RAW_COLS)
            self.assertIn(hi.SE_KEY[k], hi.RAW_COLS)
            self.assertIn(f"{k}_30", hi.COMP_COLS)


def read_text(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def run(day, hm, payload=1.3, rid=None):
    t0 = datetime.strptime(f"{day} {hm}", "%Y%m%d %H:%M")
    return dict(run_id=rid or f"six_constvel_six_p130_full_{t0:%Y%m%d_%H%M%S}", t0=t0, payload_kg=payload)


class Eligibility(unittest.TestCase):
    def test_rules(self):
        r = run("20261210", "10:00")
        day = r["t0"].date()
        logs = {day: [datetime(2026, 12, 10, 9, 40), r["t0"]]}
        warm_ok = [dict(t0=datetime(2026, 12, 10, 9, 40), result="暖機完成")]
        warm_cap = [dict(t0=datetime(2026, 12, 10, 9, 40), result="達最長時間 30 分鐘，未達穩定")]
        warm_stop = [dict(t0=datetime(2026, 12, 10, 9, 40), result="停止（溫度達上限：J0 51.0 °C）")]
        warm_late = [dict(t0=datetime(2026, 12, 10, 10, 30), result="暖機完成")]       # 在這次之後
        warm_other_day = [dict(t0=datetime(2026, 12, 9, 9, 40), result="暖機完成")]
        self.assertEqual(hi.eligibility(r, warm_ok, logs, {}), (True, "暖機後"))
        self.assertTrue(hi.eligibility(r, warm_cap, logs, {})[0])
        ok, why = hi.eligibility(r, warm_stop, logs, {})
        self.assertFalse(ok); self.assertIn("暖機未完成", why)
        self.assertFalse(hi.eligibility(r, warm_late, logs, {})[0])
        self.assertFalse(hi.eligibility(r, warm_other_day, logs, {})[0])
        self.assertEqual(hi.eligibility(r, [], {day: [r["t0"]]}, {}), (False, "冷機（前面沒有暖機）"))
        legacy = {day: [datetime(2026, 12, 10, 9, 5), r["t0"]]}             # 舊資料：當天 55 分鐘前就開始動
        ok, why = hi.eligibility(r, [], legacy, {})
        self.assertTrue(ok); self.assertIn("55 分鐘", why)
        short = {day: [datetime(2026, 12, 10, 9, 45), r["t0"]]}             # 只早 15 分鐘、沒有暖機程式 → 不算
        self.assertFalse(hi.eligibility(r, [], short, {})[0])
        self.assertEqual(hi.eligibility(r, warm_ok, logs, {"exclude": [r["run_id"]]}), (False, "health_notes 排除"))

    def test_most_recent_warmup_and_idle_gap(self):
        """
        12/14 起：只看這次之前最近一次暖機，暖機結束後中間不能隔太久（午休關機）；當天有暖機紀錄就不用舊規則。
        仿 12/10：上午 10:49 暖機完成（9 分鐘）→ 11:00 FULL → 11:15 取放 → 午休 → 下午……
        """
        T = lambda hm: datetime.strptime(f"20261210 {hm}", "%Y%m%d %H:%M")
        am = dict(t0=T("10:49"), t_end=T("10:58"), result="暖機完成")
        pm_abort = dict(t0=T("14:19"), t_end=T("14:30"), result="中止（Ctrl+C）")
        pm_ok = dict(t0=T("14:19"), t_end=T("15:05"), result="暖機完成")          # 第三版冷機開始，46 分鐘
        r_am, r_pm = run("20261210", "11:00"), run("20261210", "15:08")
        day = r_am["t0"].date()
        logs = {day: [T("10:44"), T("10:49"), T("11:00"), T("11:14"), T("11:15"), T("14:19"), T("15:08")]}
        self.assertEqual(hi.eligibility(r_am, [am], logs, {}), (True, "暖機後"))
        ok, why = hi.eligibility(r_pm, [am, pm_abort], logs, {})       # 下午暖機中止：不能因為上午完成就算
        self.assertFalse(ok); self.assertIn("暖機未完成（中止（Ctrl+C））", why)
        ok, why = hi.eligibility(r_pm, [am], logs, {})                  # 下午沒暖機就跑：中間午休隔了 3 小時
        self.assertFalse(ok); self.assertIn("暖機後中間隔了", why)
        self.assertEqual(hi.eligibility(r_pm, [am, pm_ok], logs, {}), (True, "暖機後"))   # 從暖機「結束」算起
        no_end = dict(pm_ok); del no_end["t_end"]                        # 沒有結束時間：從開始算，46 分鐘 > 30
        self.assertFalse(hi.eligibility(r_pm, [am, no_end], logs, {})[0])
        # 暖機後一直有在量（相鄰紀錄 ≤ 30 分），50 分鐘後的 FULL 仍算
        r_late = run("20261210", "11:50")
        busy = {day: logs[day][:5] + [T("11:30"), T("11:50")]}
        self.assertEqual(hi.eligibility(r_late, [am], busy, {}), (True, "暖機後"))
        # 當天有暖機紀錄、但這次在第一次暖機之前：不用舊規則（就算當天已動 60 分鐘）
        r_early = run("20261210", "10:40")
        early_logs = {day: [T("09:40"), T("10:10"), T("10:40")]}
        self.assertEqual(hi.eligibility(r_early, [am], early_logs, {}), (False, "冷機（前面沒有暖機）"))

    def test_log_times_skip_analysis_folders(self):
        """analysis 底下的分析輸出（例如午休時跑的分析）不算上機紀錄，免得把午休的空檔補起來。"""
        root = tempfile.mkdtemp()
        try:
            for p in (("data_1210", "SIX", "six_constvel_six_p130_full_20261210_110000"),
                      ("data_1210", "analysis", "pick_vs_six_20261210_123000"),
                      ("data_1210", "PICK", "pick_place_p130_full_20261210_111525")):
                os.makedirs(os.path.join(root, *p))
            got = hi.log_times(root)
            self.assertEqual(sorted(t.strftime("%H:%M") for t in got[date(2026, 12, 10)]), ["11:00", "11:15"])
        finally:
            shutil.rmtree(root, ignore_errors=True)

    def test_find_warmups_end_time(self):
        """暖機結束時間 = 資料夾時間 + 最後一批 t_min；沒有批或讀不到 → 等於開始時間。"""
        root = tempfile.mkdtemp()
        try:
            cases = (("six_warmup_full_20261210_141915", dict(result="暖機完成", history=[dict(t_min=2.3), dict(t_min=46.5)])),
                     ("six_warmup_full_20261210_160000", dict(result="中止（第 1 批 timeout）", history=[])))
            for name, h in cases:
                d = os.path.join(root, "data_1210", "WARMUP", name)
                os.makedirs(d)
                with open(os.path.join(d, "warmup_history.json"), "w", encoding="utf-8") as fh:
                    json.dump(h, fh, ensure_ascii=False)
            w = hi.find_warmups(root)
            self.assertEqual([x["result"] for x in w], ["暖機完成", "中止（第 1 批 timeout）"])
            self.assertEqual(w[0]["t_end"], datetime(2026, 12, 10, 14, 19, 15) + timedelta(minutes=46.5))
            self.assertEqual(w[1]["t_end"], w[1]["t0"])
        finally:
            shutil.rmtree(root, ignore_errors=True)


def daily_rows(spec):
    """spec：[(day, joint, hi, [各次換算後的值], se)] → daily_table 的輸入列（合格）。"""
    rows = []
    for day, j, k, vals, se in spec:
        for n, v in enumerate(vals):
            r = dict(robot="UR5-2022", payload_kg=1.3, day=day, joint=j, eligible=1, run_id=f"{day}-{n}",
                     T_fit=30.0, T_low=30.0, T_high=30.0)
            for kk in hi.HIS:
                r[f"{kk}_30"], r[f"se_{kk}_30"] = (v, se) if kk == k else (float("nan"), float("nan"))
            rows.append(r)
    return rows


class Baseline(unittest.TestCase):
    def test_t_table(self):
        self.assertAlmostEqual(hi.t975(1), 12.706)
        self.assertAlmostEqual(hi.t975(4), 2.776)
        self.assertAlmostEqual(hi.t975(30), 2.042)
        self.assertAlmostEqual(hi.t975(60), 2.001, places=3)
        self.assertTrue(math.isnan(hi.t975(0)))

    def test_daily_mean_and_se(self):
        d = hi.daily_table(daily_rows([("2026-12-10", 0, "tau02", [7.0, 7.2], 0.02)]))
        self.assertEqual(len(d), 1)
        self.assertAlmostEqual(d[0]["value"], 7.1)
        self.assertEqual(d[0]["n"], 2)
        self.assertAlmostEqual(d[0]["sd_runs"], np.std([7.0, 7.2], ddof=1))
        self.assertAlmostEqual(d[0]["se"], 0.02 / math.sqrt(2))

    def test_ineligible_and_nan_skipped(self):
        rows = daily_rows([("2026-12-10", 0, "Tc", [7.0], 0.01), ("2026-12-11", 0, "Tc", [9.0], 0.01)])
        rows[1]["eligible"] = 0
        d = hi.daily_table(rows)
        self.assertEqual([x["day"] for x in d], ["2026-12-10"])

    def test_mdc_with_baseline(self):
        vals = [7.00, 7.04, 6.98, 7.02]
        spec = [(f"2026-12-{10 + i}", 0, "tau02", [v], 0.01) for i, v in enumerate(vals)]
        spec.append(("2026-12-20", 0, "tau02", [7.30], 0.01))              # 基準以後：+4%
        spec.append(("2026-12-21", 0, "tau02", [7.02], 0.01))              # 基準以後：在範圍內
        b = hi.baseline_table(hi.daily_table(daily_rows(spec)), baseline_until="2026-12-13")[0]
        n, s = 4, np.std(vals, ddof=1)
        self.assertEqual((b["n_days"], b["kind"]), (4, "基準"))
        self.assertAlmostEqual(b["mean"], np.mean(vals))
        self.assertAlmostEqual(b["s_day"], s)
        self.assertAlmostEqual(b["mdc"], hi.t975(n - 1) * s * math.sqrt(1 + 1 / n))
        self.assertEqual([(m["day"], m["out"]) for m in b["monitored"]], [("2026-12-20", True), ("2026-12-21", False)])

    def test_provisional_mdc_from_within_day(self):
        spec = [("2026-12-10", 2, "B", [27.0, 27.6, 27.3], 0.3), ("2026-12-14", 2, "B", [27.9, 27.5], 0.3)]
        b = hi.baseline_table(hi.daily_table(daily_rows(spec)))[0]
        s1, s2 = np.std([27.0, 27.6, 27.3], ddof=1), np.std([27.9, 27.5], ddof=1)
        s_w = math.sqrt((2 * s1 ** 2 + 1 * s2 ** 2) / 3)
        self.assertEqual((b["n_days"], b["kind"], b["dof_w"]), (2, "下限", 3))
        self.assertAlmostEqual(b["s_w"], s_w)
        self.assertAlmostEqual(b["mdc"], 1.96 * math.sqrt(2) * s_w)
        self.assertEqual(b["monitored"], [])                              # 沒給 baseline_until → 不判定

    def test_provisional_never_flags(self):
        spec = [("2026-12-10", 0, "Tc", [7.0, 7.01], 0.01), ("2026-12-20", 0, "Tc", [8.0], 0.01)]
        b = hi.baseline_table(hi.daily_table(daily_rows(spec)), baseline_until="2026-12-10")[0]
        self.assertEqual(b["kind"], "下限")
        self.assertEqual([m["out"] for m in b["monitored"]], [False])    # 只有下限時差再大也不說「超出」

    def test_single_day_no_mdc(self):
        b = hi.baseline_table(hi.daily_table(daily_rows([("2026-12-10", 0, "Tc", [7.0], 0.01)])))[0]
        self.assertEqual(b["kind"], "無")
        self.assertTrue(math.isnan(b["mdc"]))


class EndToEnd(Base):
    """假的資料根目錄：12/10 冷機一次 + 暖機後兩次（其中一次 +2 °C），12/12 暖機後一次（電流 +1%）。"""

    def setUp(self):
        patcher = mock.patch.object(hi, "run_indicators", memo_indicators)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.root = tempfile.mkdtemp(dir=self.tmp.name)
        self.data = os.path.join(self.root, "data")
        self.out = os.path.join(self.root, "health")
        self.paths = {}
        for day, hm, kw in (("20261210", "090000", {}), ("20261210", "100500", {}),
                            ("20261210", "102500", dict(temp=32.0)), ("20261212", "100000", dict(scale=1.01))):
            rid = f"six_constvel_six_p130_full_{day}_{hm}"
            self.paths[(day, hm)] = variant(self.base, os.path.join(self.data, f"data_{day[4:]}", "SIX", rid, rid + ".csv"), **kw)
        for day, hm, res in (("20261210", "094000", "暖機完成"), ("20261212", "093000", "暖機完成")):
            d = os.path.join(self.data, f"data_{day[4:]}", "WARMUP", f"six_warmup_full_{day}_{hm}")
            os.makedirs(d)
            with open(os.path.join(d, "warmup_history.json"), "w", encoding="utf-8") as fh:
                json.dump(dict(result=res, history=[]), fh, ensure_ascii=False)

    def analyze(self, **kw):
        with contextlib.redirect_stdout(io.StringIO()):
            return hi.analyze(self.data, self.out, plot=kw.pop("plot", False), log=lambda *a: None, **kw)

    def test_full_flow(self):
        out_dir, rows, daily, base, lines = self.analyze(now=datetime(2026, 12, 12, 12, 0, 0), plot=HAS_MPL)
        self.assertEqual(os.path.basename(out_dir), "health_20261212_120000")
        files = set(os.listdir(out_dir))
        self.assertTrue({"health_record.csv", "health_daily.csv", "health_baseline.csv", "summary.txt"} <= files)
        if HAS_MPL:
            self.assertTrue({"hi_trend_ur52022_p130.png", "friction_curve_ur52022_p130.png"} <= files)
        self.assertEqual(len(rows), 4 * 6)
        elig = {(r["day"], r["time"]): r["eligible"] for r in rows if r["joint"] == 0}
        self.assertEqual(elig, {("2026-12-10", "09:00:00"): 0, ("2026-12-10", "10:05:00"): 1,
                                ("2026-12-10", "10:25:00"): 1, ("2026-12-12", "10:00:00"): 1})
        # 12/10 兩次電流相同，一次記 30 °C、一次記 32 °C：當天的值 = (x + x / (1 + 2k)) / 2
        x30 = {(r["joint"], k): float(r[f"{k}_30"]) for r in rows if r["time"] == "10:05:00" for k in hi.HIS}
        d10 = [d for d in daily if d["day"] == "2026-12-10"]
        self.assertEqual(len(d10), 6 * len(hi.HIS))
        for d in d10:
            x, k = x30[(d["joint"], d["hi"])], hi.TEMP_COEF[d["hi"]][d["joint"]]
            self.assertEqual(d["n"], 2)
            self.assertAlmostEqual(d["value"], 0.5 * (x + x / (1 + 2 * k)), places=9)
        # 12/12（30 °C）電流 +1% → 每個指標都是 12/10 那次 30 °C 的 1.01 倍
        for d in [d for d in daily if d["day"] == "2026-12-12"]:
            self.assertAlmostEqual(d["value"] / x30[(d["joint"], d["hi"])], 1.01, places=6)
        b = next(x for x in base if x["joint"] == 0 and x["hi"] == "tau02")
        self.assertEqual((b["n_days"], b["kind"]), (2, "下限"))
        text = read_text(os.path.join(out_dir, "summary.txt"))
        self.assertIn("冷機（前面沒有暖機）", text)
        self.assertIn("溫度係數檢查", text)
        with open(os.path.join(out_dir, "health_record.csv"), encoding="utf-8-sig") as fh:
            rec = list(csv.DictReader(fh))
        self.assertEqual(len(rec), 24)
        self.assertEqual(rec[0]["hi_version"], hi.HI_VERSION)

    def test_cache_reuse_and_invalidation(self):
        self.analyze(now=datetime(2026, 12, 12, 12, 0, 0))
        with mock.patch.object(hi, "run_indicators", wraps=hi.run_indicators) as spy:
            out2, rows2, *_ = self.analyze(now=datetime(2026, 12, 12, 12, 0, 1))
            self.assertEqual(spy.call_count, 0, "CSV 都沒變，應該全部用快取")
            os.utime(self.paths[("20261212", "100000")], (1e9, 1e9))        # 改修改時間 → 這一次重算
            self.analyze(now=datetime(2026, 12, 12, 12, 0, 2))
            self.assertEqual(spy.call_count, 1)
            self.analyze(now=datetime(2026, 12, 12, 12, 0, 3), refresh=True)
            self.assertEqual(spy.call_count, 5)
        self.assertIn("快取 4", read_text(os.path.join(out2, "summary.txt")))

    def test_cached_values_identical(self):
        _, rows1, *_ = self.analyze(now=datetime(2026, 12, 12, 12, 0, 0))
        _, rows2, *_ = self.analyze(now=datetime(2026, 12, 12, 12, 0, 1))
        for a, b in zip(rows1, rows2):
            for k in hi.RAW_COLS + hi.COMP_COLS:
                va, vb = float(a[k]), float(b[k])
                self.assertTrue((math.isnan(va) and math.isnan(vb)) or abs(va - vb) <= 1e-9 * max(1, abs(va)), k)

    def test_notes_robot_and_bad_json(self):
        with open(os.path.join(self.data, "data_1212", "health_notes.json"), "w", encoding="utf-8") as fh:
            json.dump({"robot": "UR5-2016", "room_temp_c": 21.5}, fh)
        _, rows, daily, base, _ = self.analyze(now=datetime(2026, 12, 12, 12, 0, 0))
        self.assertEqual({r["robot"] for r in rows if r["day"] == "2026-12-12"}, {"UR5-2016"})
        self.assertEqual({b["series"] for b in base}, {("UR5-2022", 1.3), ("UR5-2016", 1.3)})
        with open(os.path.join(self.data, "data_1212", "health_notes.json"), "w", encoding="utf-8") as fh:
            fh.write("{robot: UR5-2016")
        with self.assertRaises(hi.HealthDataError):
            self.analyze(now=datetime(2026, 12, 12, 12, 0, 1))

    def test_short_run_not_eligible(self):
        """中途停止（只有前半段）的那一次：段數不足，不算數。"""
        p = self.paths[("20261212", "100000")]
        df = pd.read_csv(p)
        df.iloc[: len(df) // 3].to_csv(p, index=False)
        _, rows, daily, *_ = self.analyze(now=datetime(2026, 12, 12, 12, 0, 0))
        r = [r for r in rows if r["day"] == "2026-12-12"]
        self.assertTrue(all(x["eligible"] == 0 and "段數不足" in x["reason"] for x in r))
        self.assertNotIn("2026-12-12", {d["day"] for d in daily})

    def test_no_runs(self):
        os.makedirs(os.path.join(self.root, "empty", "data_1201"))
        with self.assertRaises(hi.HealthDataError):
            hi.analyze(os.path.join(self.root, "empty"), self.out, plot=False, log=lambda *a: None)

    def test_main_rejects_bad_date(self):
        with contextlib.redirect_stdout(io.StringIO()) as buf:
            rc = hi.main(["--data-root", self.data, "--out-root", self.out, "--baseline-until", "2026-12-31",
                          "--no-plot"])
        self.assertEqual(rc, 2)
        self.assertIn("YYYYMMDD", buf.getvalue())
        self.assertFalse(os.path.exists(self.out))


if __name__ == "__main__":
    unittest.main()
