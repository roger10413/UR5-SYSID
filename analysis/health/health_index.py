# -*- coding: utf-8 -*-
"""
UR5 關節健康指標（摩擦）：定義與分析流程
==========================================

不連線、不動手臂：只讀已存好的上機資料（六軸定速 FULL 的 CSV），算指標、累積紀錄、畫趨勢圖。

★ 健康檢查（每次上機固定做，約 30～75 分鐘：熱機約 30 分、冷機約 60～75 分）
   ur5_goto_pose.py SIX → ur5_six_axis_warmup.py（FULL，判定「暖機完成」）→ ur5_six_axis_ident.py（CONSTVEL、FULL）
   指標只用六軸定速 FULL（姿態 SIX）的 CSV；暖機批只拿來判斷這一次是不是在暖機之後。

★ 指標（每軸；正反轉合併；電流 × K_AXIS 換算成 N·m）
   1. τ02：0.02 rad/s 的摩擦力矩 (τ(+v) − τ(−v)) / 2，升速、降速兩趟各配一對再平均。
           不靠摩擦模型；重力（只跟位置有關）和科氏力（跟速度平方成正比）在正反相減時消掉。
   2. Tc ：0.05～0.20 rad/s 五檔回歸 τ = B·qd + C·方向、正反合併的 Tc（同 ur5_six_axis_ident.analyze_constvel）。
   3. B30：同一回歸的 B。
   4. τ20：0.20 rad/s 的摩擦力矩，算法同 τ02（hi-v2 起）。≈ Tc + B·0.20，手腕有 22～26% 是黏滯項，
           B 變（潤滑）它也會變，但不必除以速度差，雜訊和 Tc 差不多（手腕同日重複 0.6～2.1%，B 是 3.7～10.7%）。
   四個都換算到 30 °C：X30 = X / (1 + k·(T − 30))；T 是用到的定速段樣本的平均關節溫度，k 見 TEMP_COEF。
   判定用：τ02、Tc 六軸都用；B30 用 J0～J2（手腕的 B 同日重複差 4～11%，只記錄，照樣鑑別）；
           τ20 用 J3～J5（補上手腕看潤滑的指標；J0～J2 由 B30 負責，τ20 只記錄）。

   為什麼這樣選（11/26、11/30 六軸定速 FULL，熱機的 5 次）：
   - τ02、Tc 同日重複差 0.1～0.7%（J5 約 2.4%）；B 約 2～4%。B 是高、低速摩擦的差除以速度差，雜訊被放大。
   - B 對溫度最敏感（約 −3.3～−4.3 %/°C），Tc、τ02 小很多（約 −0.2～−1.2 %/°C）。
   - 0.05～0.20 和暖機程式每批的速度相同；B 的 k（J0～J2）和暖機程式 B_TEMP_COEF 相同。

★ 哪幾次算數（12/14 起）
   當天有暖機程式（FULL）紀錄：只看這次之前「最近一次」暖機，結果要是「暖機完成」或「達最長時間」，
   而且從那次暖機結束到這次開始，當天相鄰兩筆上機紀錄（資料夾開始時間）都沒有隔超過 MAX_IDLE_MIN
   （隔太久中間可能停過機、又變冷，例如午休；暖機程式第三版冷機開始要 45～60 分鐘，中途中止的機會也比以前大）。
   當天完全沒有暖機程式紀錄（舊資料）：當天第一筆紀錄比這次早 LEGACY_WARM_MIN 分鐘以上才算（11/26 先做了一小時別的實驗）。
   冷機、定速段數不足、health_notes.json 排除的照樣記錄，不算進每天的值。

★ 每天的值、基準與最小可偵測變化（MDC）
   每天的值 = 當天合格各次換算後的平均。基準 = --baseline-until 那天以前（含）的天；沒給就全部當基準、不判定。
   基準 ≥ 3 天：s = 基準各天的標準差，MDC = t(0.975, n − 1) · s · √(1 + 1/n)：
                新的一天和基準平均的差超過 MDC，有 95% 的信心不是量測雜訊。
   基準 < 3 天：用同一天重複的合併標準差 s_w 估下限 MDC = 1.96 · √2 · s_w（圖上虛線）；跨天的變化只會更大。

★ 每天的資料夾可放 health_notes.json（可省略）
   {"robot": "UR5-2016", "room_temp_c": 22.5, "power_on": "08:50",
    "exclude": ["six_constvel_six_p130_full_20261210_093000"], "note": "..."}
   robot 沒寫就是主線那台（UR5-2022）。不同手臂、不同負載（資料夾名稱的 p130、p231、p000）分開算基準和畫圖。

★ 用法（在 repo 根目錄）
   python analysis/health/health_index.py
   python analysis/health/health_index.py --baseline-until 20261231
   選項：--data-root（預設 F:\\cluade_code\\ur5）、--out-root（預設 <data-root>\\health）、--refresh（不用快取全部重算）、
         --no-plot
   輸出：<out-root>\\health_<時間戳>\\ health_record.csv（每次 × 每軸）、health_daily.csv、health_baseline.csv、
         summary.txt、hi_trend_<手臂>_<負載>.png、friction_curve_<手臂>_<負載>.png
   上一次輸出的 health_record.csv 當快取：CSV 沒變（大小、修改時間）就不重算，只算新的那幾次（每次約 40 秒）。
"""

import argparse
import csv
import glob
import json
import math
import os
import re
import sys
from datetime import date, datetime, timedelta

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "analysis", "lib"))
import constvel_fit as cf   # noqa: E402  定速回歸（analyze_angle_window、combine_directions）、K_AXIS、窗口；不 import 上機程式

# ============================================================
# 指標定義（改了速度組或配對方式就換 HI_VERSION，快取會全部重算）
# ============================================================

HI_VERSION = "hi-v2"   # hi-v1 → hi-v2（12/15）：加 τ20，手腕 J3～J5 判定；其他不變
POSE = "SIX"
FIT_SPEEDS = (0.05, 0.08, 0.12, 0.16, 0.20)      # B、Tc 的回歸速度（同暖機程式 BLOCK_SPEEDS）
LOW_SPEED = 0.02                                  # τ02 的速度
HIGH_SPEED = 0.20                                 # τ20 的速度（FULL 的最高檔）
CURVE_SPEEDS = tuple(cf.SPEED_LEVELS)            # 摩擦曲線（FULL 的九檔）
MIN_FIT_SEG = 2 * len(FIT_SPEEDS)                 # FULL 每個方向每軸應有 10 段（五檔 × 升速、降速兩趟）
T_REF_C = 30.0
TEMP_MIN_VALID_C = 10.0                           # 同暖機程式：低於這個值當成讀不到（控制器讀不到時可能回傳 0）
LEGACY_WARM_MIN = 30.0                            # 當天沒有暖機程式紀錄時：當天第一筆紀錄比這次早幾分鐘以上算熱機
MAX_IDLE_MIN = 30.0                               # 暖機結束到這次之間，相鄰兩筆上機紀錄（開始時間）最多隔幾分鐘
WARM_OK = ("暖機完成", "達最長時間")               # 暖機程式 FULL 的結果開頭是這兩種，之後的定速才算數
MIN_BASE_DAYS = 3                                 # 基準至少幾天才用跨天標準差算 MDC
DEFAULT_ROBOT = "UR5-2022"

HIS = ("tau02", "Tc", "B", "tau20")
HI_LABEL = {"tau02": "τ_f(0.02)", "Tc": "Tc", "B": "B30", "tau20": "τ_f(0.20)"}
HI_UNIT = {"tau02": "N·m", "Tc": "N·m", "B": "N·m·s/rad", "tau20": "N·m"}
JUDGE = {"tau02": (0, 1, 2, 3, 4, 5), "Tc": (0, 1, 2, 3, 4, 5), "B": (0, 1, 2), "tau20": (3, 4, 5)}
T_KEY = {"tau02": "T_low", "Tc": "T_fit", "B": "T_fit", "tau20": "T_high"}
SE_KEY = {"tau02": "se_tau02", "Tc": "sd_Tc", "B": "sd_B", "tau20": "se_tau20"}

# 溫度係數 k [1/°C]：X30 = X / (1 + k·(T − 30))。
#   B 的 J0～J2 = 暖機程式 B_TEMP_COEF（11/30 擬合；測試會比對兩者相同）。
#   其他：11/26（四次，含 09:05 冷機）、11/30（兩次）六軸定速 FULL，共同斜率＋每天各自截距擬合；
#   |k| < 2 倍標準差的設 0（和 0 分不出來，換算只會加雜訊）。
#   擬合時溫度和「跑了多久」一起變，分不開；冷卻測試後重估（summary 的「溫度係數檢查」會用目前的資料重新擬合）。
TEMP_COEF = {
    "B":     (-0.033, -0.043, -0.041, -0.014, -0.015, -0.021),
    "Tc":    (-0.0069, -0.0046, -0.0123, 0.0, 0.0, 0.0),
    "tau02": (-0.0061, -0.0060, -0.0083, -0.0022, +0.0025, 0.0),
    # τ20（12/15）：11/26、11/30、12/10 全部紀錄（含 11/26 09:05 冷機）以同一方法擬合；J4 −0.11±0.09 設 0。
    #   J1 −2.64±1.23 剛好過 2 倍標準差，不準；冷卻測試後和其他係數一起重估。
    "tau20": (-0.0135, -0.0264, -0.0258, -0.0043, 0.0, -0.0062),
}

RUN_RE = re.compile(r"^six_constvel_(?P<pose>[a-z0-9]+)_p(?P<payload>\d+)_full_(?P<ts>\d{8}_\d{6})$")
TS_RE = re.compile(r"_(\d{8}_\d{6})$")
NAN = float("nan")

RUN_COLS = ["run_id", "day", "time", "robot", "payload_kg", "eligible", "reason", "room_temp_c", "power_on", "note",
            "joint"]
RAW_COLS = ["T_fit", "T_low", "tau02", "se_tau02", "n_tau02", "Tc", "sd_Tc", "B", "sd_B", "B_pos", "B_neg",
            "n_fit_pos", "n_fit_neg", "T_high", "tau20", "se_tau20", "n_tau20"]
COMP_COLS = ["tau02_30", "se_tau02_30", "Tc_30", "se_Tc_30", "B_30", "se_B_30", "tau20_30", "se_tau20_30"]
CURVE_COLS = [f"tauf_{v:g}" for v in CURVE_SPEEDS] + [f"se_tauf_{v:g}" for v in CURVE_SPEEDS]
META_COLS = ["csv_path", "csv_size", "csv_mtime", "k_axis", "hi_version"]
INT_COLS = {"n_tau02", "n_tau20", "n_fit_pos", "n_fit_neg", "joint", "eligible", "csv_size", "csv_mtime"}

class HealthDataError(Exception):
    """資料本身的問題（找不到六軸定速 FULL、health_notes.json 格式錯）：印出原因就好，不印 traceback。"""


T975 = (12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131,
        2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042)


def t975(dof):
    """t 分布雙尾 95% 的臨界值（自由度 1～30 查表，> 30 用內插逼近 1.96）。"""
    if dof < 1:
        return NAN
    if dof <= len(T975):
        return T975[dof - 1]
    return 1.960 + (T975[-1] - 1.960) * len(T975) / dof


def _fnum(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return NAN
    return v


def _inum(x, default=0):
    v = _fnum(x)
    return int(v) if math.isfinite(v) else default


def _mean_finite(a):
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    return float(a.mean()) if a.size else NAN


# ============================================================
# 找資料
# ============================================================

def default_data_root():
    for p in (os.environ.get("UR5_DATA_ROOT"), r"F:\cluade_code\ur5", r"F:\cluade_code\ur5"):
        if p and os.path.isdir(p):
            return p
    return r"F:\cluade_code\ur5"


def folder_time(name):
    m = TS_RE.search(name)
    return datetime.strptime(m.group(1), "%Y%m%d_%H%M%S") if m else None


def day_dir_of(data_root, path):
    """path 所在的 data_* 資料夾。"""
    return os.path.join(data_root, os.path.relpath(path, data_root).split(os.sep)[0])


def find_runs(data_root):
    """data_*（含子資料夾）裡姿態 SIX 的六軸定速 FULL，每個資料夾一筆（CSV 檔名 = 資料夾名稱 .csv）。"""
    runs = []
    for d in sorted(glob.glob(os.path.join(data_root, "data_*", "**", "six_constvel_*_full_*"), recursive=True)):
        name = os.path.basename(d)
        m = RUN_RE.match(name)
        path = os.path.join(d, name + ".csv")
        if not (m and os.path.isdir(d) and os.path.isfile(path)) or m.group("pose").upper() != POSE:
            continue
        runs.append(dict(run_id=name, path=path, day_dir=day_dir_of(data_root, d),
                         t0=datetime.strptime(m.group("ts"), "%Y%m%d_%H%M%S"),
                         payload_kg=int(m.group("payload")) / 100.0))
    return sorted(runs, key=lambda r: r["t0"])


def find_warmups(data_root):
    """
    暖機程式 FULL 的紀錄：開始時間 t0、結束時間 t_end（t0 + 最後一批的 t_min；沒有批 = t0）與結果
    （warmup_history.json 的 result）。
    """
    out = []
    for f in glob.glob(os.path.join(data_root, "data_*", "**", "six_warmup_full_*", "warmup_history.json"),
                       recursive=True):
        t = folder_time(os.path.basename(os.path.dirname(f)))
        try:
            with open(f, encoding="utf-8") as fh:
                h = json.load(fh)
            res = str(h.get("result", ""))
            last = _fnum((h.get("history") or [{}])[-1].get("t_min"))
        except (OSError, ValueError, AttributeError):
            res, last = "（讀不到 warmup_history.json）", NAN
        if t:
            out.append(dict(t0=t, t_end=t + timedelta(minutes=last) if math.isfinite(last) and last > 0 else t,
                            result=res, path=f))
    return sorted(out, key=lambda w: w["t0"])


def log_times(data_root):
    """
    data_* 裡名稱以 _YYYYMMDD_HHMMSS 結尾的上機資料夾（任何程式）→ {日期: [開始時間, …]}。
    analysis 資料夾底下的是分析輸出（例如午休時跑的分析），不是手臂在動，不列入。
    """
    out = {}
    for d in glob.glob(os.path.join(data_root, "data_*", "**", "*_*"), recursive=True):
        if "analysis" in (p.lower() for p in os.path.relpath(d, data_root).split(os.sep)):
            continue
        t = folder_time(os.path.basename(d)) if os.path.isdir(d) else None
        if t:
            out.setdefault(t.date(), []).append(t)
    return out


def read_notes(day_dir):
    """每天資料夾的 health_notes.json（沒有就回傳空 dict；格式錯就丟 HealthDataError，不猜）。"""
    p = os.path.join(day_dir, "health_notes.json")
    if not os.path.isfile(p):
        return {}
    try:
        with open(p, encoding="utf-8-sig") as fh:
            notes = json.load(fh)
    except ValueError as e:
        raise HealthDataError(f"{p} 不是合法的 JSON：{e}") from e
    if not isinstance(notes, dict):
        raise HealthDataError(f"{p} 最外層要是 {{…}}")
    return notes


def eligibility(run, warmups, logs, notes):
    """
    這一次算不算數（熱機之後）。回傳 (True/False, 原因)。規則見檔頭「哪幾次算數」：
    當天有暖機程式紀錄 → 只看這次之前最近一次暖機（不論結果）＋ 暖機結束後中間沒有隔超過 MAX_IDLE_MIN；
    當天沒有暖機程式紀錄 → 舊規則（當天已動 LEGACY_WARM_MIN 分鐘）。
    """
    if run["run_id"] in (notes.get("exclude") or []):
        return False, "health_notes 排除"
    day = run["t0"].date()
    today = [w for w in warmups if w["t0"].date() == day]
    if today:
        before = [w for w in today if w["t0"] < run["t0"]]
        if not before:
            return False, "冷機（前面沒有暖機）"
        w = before[-1]
        if not w["result"].startswith(WARM_OK):
            return False, f"暖機未完成（{w['result']}）"
        end = min(w.get("t_end", w["t0"]), run["t0"])
        pts = sorted({end, run["t0"]} | {t for t in logs.get(day, []) if end < t < run["t0"]})
        idle = max((b - a).total_seconds() / 60.0 for a, b in zip(pts, pts[1:])) if len(pts) > 1 else 0.0
        if idle > MAX_IDLE_MIN:
            return False, f"暖機後中間隔了 {idle:.0f} 分鐘（可能停過機、變冷）"
        return True, "暖機後"
    first = min(logs.get(day, []) + [run["t0"]])
    mins = (run["t0"] - first).total_seconds() / 60.0
    if mins >= LEGACY_WARM_MIN:
        return True, f"當天已動 {mins:.0f} 分鐘"
    return False, "冷機（前面沒有暖機）"


# ============================================================
# 每一次的指標
# ============================================================

def load_arrays(path):
    """
    CSV → 每欄一個 numpy 陣列（列的順序同 csv.DictReader；讀不到的值 = NaN）。
    溫度另外檢查：非有限值或低於 TEMP_MIN_VALID_C 的設成 NaN（同暖機程式）。
    """
    import pandas as pd
    df = pd.read_csv(path)
    n = len(df)
    col = (lambda c: np.array(pd.to_numeric(df[c], errors="coerce"), dtype=float) if c in df else np.full(n, NAN))
    arr = {"timestamp": col("timestamp")}
    for j in range(6):
        for k in ("actual_q", "target_qd", "actual_current"):
            arr[f"{k}_{j}"] = col(f"{k}_{j}")
        T = col(f"joint_temp_{j}")
        T[~(np.isfinite(T) & (T >= TEMP_MIN_VALID_C))] = NAN
        arr[f"joint_temp_{j}"] = T
    return arr


def plateau_segments(arr, j, speeds, lo_deg, hi_deg, k_j):
    """
    定速段（選法同單軸 analyze_angle_window）：target_qd = ±v、實際角度在窗口 [lo, hi] 內、連續 ≥ 10 個樣本。
    回傳每段 dict(v, d, t0, tau = 平均電流 × k_j [N·m], idx)。τ_f 不靠回歸，用這裡的段落；B、Tc 仍用 analyze_angle_window。
    """
    q = np.degrees(arr[f"actual_q_{j}"])
    tqd, cur, t = arr[f"target_qd_{j}"], arr[f"actual_current_{j}"], arr["timestamp"]
    in_win = (q >= lo_deg) & (q <= hi_deg)
    out = []
    for d in (+1, -1):
        for v in speeds:
            idx = np.where((np.abs(tqd - d * v) < 1e-4) & in_win)[0]
            if len(idx) == 0:
                continue
            for r in np.split(idx, np.where(np.diff(idx) != 1)[0] + 1):
                if len(r) >= 10:
                    out.append(dict(v=v, d=d, t0=float(t[r[0]]), tau=float(np.mean(cur[r])) * k_j, idx=r))
    return out


def pair_friction(segs, v):
    """同一速度：第 k 個正轉段配第 k 個反轉段（依時間），τ_f = (τ+ − τ−)/2。回傳 (平均, 標準誤, 配對數, 樣本索引)。"""
    pos = sorted([s for s in segs if s["d"] > 0 and abs(s["v"] - v) < 1e-9], key=lambda s: s["t0"])
    neg = sorted([s for s in segs if s["d"] < 0 and abs(s["v"] - v) < 1e-9], key=lambda s: s["t0"])
    m = min(len(pos), len(neg))
    if m == 0:
        return NAN, NAN, 0, np.array([], int)
    f = np.array([0.5 * (p["tau"] - n["tau"]) for p, n in zip(pos[:m], neg[:m])])
    idx = np.concatenate([s["idx"] for s in pos[:m] + neg[:m]])
    se = float(f.std(ddof=1) / math.sqrt(m)) if m > 1 else NAN
    return float(f.mean()), se, m, idx


def run_indicators(path, k_axis=cf.K_AXIS, center_deg=None):
    """
    一次六軸定速 FULL → 每軸原始指標（未換算溫度）：
      τ02、se_tau02、n_tau02、T_low；B、sd_B、Tc、sd_Tc、B_pos、B_neg、n_fit_pos、n_fit_neg、T_fit；curve {v: (τ_f, 標準誤)}。
    段落、回歸都用單軸定速的 analyze_angle_window、combine_directions（同 analyze_constvel），已乘 K_AXIS / KT_OUT。
    """
    center_deg = cf.SIX_POSE_DEG if center_deg is None else center_deg
    win = cf.window_bounds(center_deg)
    arr = load_arrays(path)
    out = {}
    for j in range(6):
        lo, hi = win[j]
        s = k_axis[j] / cf.KT_OUT
        segs = plateau_segments(arr, j, CURVE_SPEEDS, lo, hi, k_axis[j])
        fit_segs = [g for g in segs if any(abs(g["v"] - f) < 1e-9 for f in FIT_SPEEDS)]
        row = dict(n_fit_pos=sum(g["d"] > 0 for g in fit_segs), n_fit_neg=sum(g["d"] < 0 for g in fit_segs))
        row.update(B=NAN, sd_B=NAN, Tc=NAN, sd_Tc=NAN, B_pos=NAN, B_neg=NAN)
        n_speeds = [len({round(g["v"], 6) for g in fit_segs if g["d"] == d}) for d in (+1, -1)]
        if min(n_speeds) >= 2:                           # 每個方向至少兩個不同速度，回歸才有解
            try:
                fit = {d: cf._quiet(cf.analyze_angle_window, path, j, cf.KT_OUT, d, list(FIT_SPEEDS), lo, hi)
                       for d in (+1, -1)}
            except np.linalg.LinAlgError:                # 保險：回歸矩陣奇異就當成沒有結果
                fit = None
            if fit and "B" in fit[+1] and "B" in fit[-1]:
                c = cf._quiet(cf.combine_directions, fit[+1], fit[-1])
                row.update(B=c["B"] * s, sd_B=c["sd_B"] * s, Tc=c["Tc"] * s, sd_Tc=c["sd_Tc"] * s,
                           B_pos=c["B_pos"] * s, B_neg=c["B_neg"] * s)
        temps = arr[f"joint_temp_{j}"]
        row["T_fit"] = _mean_finite(temps[np.concatenate([g["idx"] for g in fit_segs])]) if fit_segs else NAN
        curve = {}
        for v in CURVE_SPEEDS:
            m, se, n, idx = pair_friction(segs, v)
            curve[v] = (m, se)
            if abs(v - LOW_SPEED) < 1e-9:
                row.update(tau02=m, se_tau02=se, n_tau02=n, T_low=_mean_finite(temps[idx]) if n else NAN)
            if abs(v - HIGH_SPEED) < 1e-9:
                row.update(tau20=m, se_tau20=se, n_tau20=n, T_high=_mean_finite(temps[idx]) if n else NAN)
        row["curve"] = curve
        out[j] = row
    return out


def compensate(x, T, k, t_ref=T_REF_C):
    """X30 = X / (1 + k·(T − t_ref))。k = 0 原樣回傳；k ≠ 0 但溫度讀不到回傳 NaN（不拿沒換算的值冒充）。"""
    if not math.isfinite(x):
        return NAN
    if not k:
        return x
    if not math.isfinite(T):
        return NAN
    d = 1.0 + k * (T - t_ref)
    return x / d if d > 0.1 else NAN


def compensated(raw_j, j, coef=TEMP_COEF):
    out = {}
    for hi in HIS:
        x = _fnum(raw_j.get(hi))
        c = compensate(x, _fnum(raw_j.get(T_KEY[hi])), coef[hi][j])
        f = c / x if (math.isfinite(c) and x) else NAN
        out[f"{hi}_30"] = c
        out[f"se_{hi}_30"] = _fnum(raw_j.get(SE_KEY[hi])) * f
    return out


def make_rows(run, raw, ok, why, notes, coef=TEMP_COEF, k_axis=cf.K_AXIS):
    """一次 × 六軸 → 紀錄列（原始 + 換算 + 是否算數）。段數不足的軸不算數。"""
    st = os.stat(run["path"])
    rows = []
    for j in range(6):
        rj = raw[j]
        n_fit = min(int(rj.get("n_fit_pos", 0)), int(rj.get("n_fit_neg", 0)))
        good, reason = ok, why
        if n_fit < MIN_FIT_SEG:
            good, reason = False, f"{why}；定速段數不足（{rj.get('n_fit_pos', 0)}/{rj.get('n_fit_neg', 0)}，"\
                                  f"每個方向要 {MIN_FIT_SEG}）"
        elif not all(math.isfinite(_fnum(rj.get(k))) for k in ("T_fit", "T_low", "T_high")):
            reason = f"{why}；溫度讀不到（有溫度係數的指標不算）"
        row = dict(run_id=run["run_id"], day=run["t0"].date().isoformat(), time=run["t0"].strftime("%H:%M:%S"),
                   robot=str(notes.get("robot") or DEFAULT_ROBOT), payload_kg=run["payload_kg"],
                   eligible=int(bool(good)), reason=reason, room_temp_c=notes.get("room_temp_c", ""),
                   power_on=notes.get("power_on", ""), note=notes.get("note", ""), joint=j)
        row.update({k: rj.get(k, NAN) for k in RAW_COLS})
        row.update(compensated(rj, j, coef))
        for v in CURVE_SPEEDS:
            m, se = rj.get("curve", {}).get(v, (NAN, NAN))
            row[f"tauf_{v:g}"], row[f"se_tauf_{v:g}"] = m, se
        row.update(csv_path=run["path"], csv_size=st.st_size, csv_mtime=int(st.st_mtime),
                   k_axis="/".join(f"{k:g}" for k in k_axis), hi_version=HI_VERSION)
        rows.append(row)
    return rows


# ============================================================
# 快取（上一次輸出的 health_record.csv）
# ============================================================

def cache_key(run_id, size, mtime, k_axis_str, version=HI_VERSION):
    return (run_id, int(size), int(mtime), k_axis_str, version)


def load_cache(out_root):
    """最新一個 health_*/health_record.csv → {cache_key: 原始指標 {j: …}}（六軸齊全才收）。"""
    recs = sorted(glob.glob(os.path.join(out_root, "health_*", "health_record.csv")), reverse=True)
    if not recs:
        return {}, None
    by = {}
    with open(recs[0], encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                key = cache_key(r["run_id"], int(float(r["csv_size"])), int(float(r["csv_mtime"])), r["k_axis"],
                                r["hi_version"])
                j = int(r["joint"])
            except (KeyError, ValueError):
                continue
            raw = {k: (_inum(r[k]) if k in INT_COLS else _fnum(r[k])) for k in RAW_COLS if k in r}
            raw["curve"] = {v: (_fnum(r.get(f"tauf_{v:g}")), _fnum(r.get(f"se_tauf_{v:g}"))) for v in CURVE_SPEEDS}
            by.setdefault(key, {})[j] = raw
    return {k: v for k, v in by.items() if sorted(v) == list(range(6))}, recs[0]


# ============================================================
# 每天的值、基準、MDC
# ============================================================

def series_key(row):
    return (str(row["robot"]), float(row["payload_kg"]))


def series_name(key):
    return f"{key[0]}，負載 {key[1]:.2f} kg"


def series_slug(key):
    return f"{re.sub(r'[^0-9a-z]+', '', key[0].lower()) or 'robot'}_p{round(key[1] * 100):03d}"


def daily_table(rows):
    """合格各次 → 每 (手臂與負載, 日期, 軸, 指標) 一筆：value（換算後平均）、se、n、sd_runs、T。"""
    groups = {}
    for r in rows:
        if not int(r["eligible"]):
            continue
        for hi in HIS:
            if math.isfinite(_fnum(r[f"{hi}_30"])):
                groups.setdefault((series_key(r), r["day"], int(r["joint"]), hi), []).append(r)
    out = []
    for (sk, day, j, hi), rr in sorted(groups.items()):
        vals = np.array([_fnum(r[f"{hi}_30"]) for r in rr])
        se = np.array([_fnum(r[f"se_{hi}_30"]) for r in rr])
        se = se[np.isfinite(se)]
        out.append(dict(series=sk, day=day, joint=j, hi=hi, value=float(vals.mean()), n=len(vals),
                        se=float(np.sqrt(np.mean(se ** 2) / len(vals))) if se.size else NAN,
                        sd_runs=float(vals.std(ddof=1)) if len(vals) > 1 else NAN,
                        T=_mean_finite([_fnum(r[T_KEY[hi]]) for r in rr])))
    return out


def baseline_table(daily, baseline_until=None, min_days=MIN_BASE_DAYS):
    """
    每 (手臂與負載, 軸, 指標)：基準天數 n、平均、跨天標準差 s_day、同日重複合併標準差 s_w、MDC 與種類、
    基準以後每天和基準平均的差（kind = 基準 時才判定超出）。baseline_until：'YYYY-MM-DD'，None = 全部當基準。
    """
    out = []
    for sk, j, hi in sorted({(d["series"], d["joint"], d["hi"]) for d in daily}):
        dd = sorted([d for d in daily if (d["series"], d["joint"], d["hi"]) == (sk, j, hi)], key=lambda d: d["day"])
        base = [d for d in dd if baseline_until is None or d["day"] <= baseline_until]
        vals = np.array([d["value"] for d in base])
        n = len(vals)
        mean = float(vals.mean()) if n else NAN
        s_day = float(vals.std(ddof=1)) if n >= 2 else NAN
        multi = [d for d in dd if d["n"] >= 2 and math.isfinite(d["sd_runs"])]
        dof_w = sum(d["n"] - 1 for d in multi)
        s_w = math.sqrt(sum((d["n"] - 1) * d["sd_runs"] ** 2 for d in multi) / dof_w) if dof_w else NAN
        if n >= min_days:
            mdc, kind = t975(n - 1) * s_day * math.sqrt(1.0 + 1.0 / n), "基準"
        elif n >= 1 and math.isfinite(s_w):
            mdc, kind = 1.96 * math.sqrt(2.0) * s_w, "下限"
        else:
            mdc, kind = NAN, "無"
        mon = []
        for d in dd:
            if baseline_until is not None and d["day"] > baseline_until:
                delta = d["value"] - mean
                mon.append(dict(day=d["day"], value=d["value"], delta=delta,
                                out=bool(kind == "基準" and math.isfinite(mdc) and abs(delta) > mdc)))
        out.append(dict(series=sk, joint=j, hi=hi, n_days=n, mean=mean, s_day=s_day, s_w=s_w, dof_w=dof_w,
                        mdc=mdc, kind=kind, base_days=[d["day"] for d in base], monitored=mon))
    return out


def fit_temp_coef(rows, sk, j, hi):
    """
    用紀錄裡的各次（含冷機，同一台、同一負載）重新擬合 k：共同斜率 + 每天各自截距（只用同一天裡的溫度變化），
    權重 1/標準誤²。回傳 dict(k, sd, n, days, span)；資料不夠（自由度 < 1 或同日溫差 < 0.5 °C）回傳 None。
    """
    rr = [r for r in rows if series_key(r) == sk and int(r["joint"]) == j
          and math.isfinite(_fnum(r[hi])) and math.isfinite(_fnum(r[T_KEY[hi]]))]
    days = sorted({r["day"] for r in rr})
    span = max([max(_fnum(r[T_KEY[hi]]) for r in rr if r["day"] == d) - min(_fnum(r[T_KEY[hi]]) for r in rr
                                                                             if r["day"] == d) for d in days] or [0.0])
    if len(rr) - len(days) - 1 < 1 or span < 0.5:
        return None
    y = np.array([_fnum(r[hi]) for r in rr])
    X = np.column_stack([[_fnum(r[T_KEY[hi]]) - T_REF_C for r in rr]] +
                        [[1.0 if r["day"] == d else 0.0 for r in rr] for d in days])
    se = np.array([_fnum(r[SE_KEY[hi]]) for r in rr])
    weighted = bool(np.all(np.isfinite(se) & (se > 0)))
    w = 1.0 / se ** 2 if weighted else np.ones(len(y))
    A = X.T @ (X * w[:, None])
    c = np.linalg.solve(A, X.T @ (w * y))
    res = y - X @ c
    s2 = float((w * res ** 2).sum() / (len(y) - X.shape[1]))
    cov = np.linalg.inv(A) * (max(s2, 1.0) if weighted else s2)   # 有權重時不讓誤差小於各次的標準誤
    ref = float(np.mean(c[1:]))
    return dict(k=float(c[0] / ref), sd=float(math.sqrt(cov[0, 0]) / abs(ref)), n=len(rr), days=len(days), span=span)


# ============================================================
# 輸出：CSV、summary、圖
# ============================================================

def _fmt(v, nd=3):
    v = _fnum(v)
    return "—" if not math.isfinite(v) else f"{v:.{nd}f}"


def write_csv(path, rows, cols):
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        wr.writeheader()
        for r in rows:
            wr.writerow({k: r.get(k, "") for k in cols})


def summary_lines(rows, daily, base, fits, info):
    L = [f"UR5 健康指標（{HI_VERSION}）  產生時間 {info['now']}",
         f"資料根目錄 {info['data_root']}：六軸定速 FULL {info['n_runs']} 次（新算 {info['n_new']}、快取 {info['n_cached']}）",
         f"基準：{'全部的天（還沒有判定）' if info['baseline_until'] is None else info['baseline_until'] + ' 以前（含）'}；"
         f"溫度換算到 {T_REF_C:.0f} °C；MDC：基準 ≥ {MIN_BASE_DAYS} 天用跨天標準差，不到用同日重複估下限", ""]
    L.append("溫度係數 k [%/°C]（X30 = X / (1 + k·(T − 30))）")
    L.append(f"{'':>10}" + "".join(f"{'J' + str(j):>8}" for j in range(6)))
    for hi in HIS:
        L.append(f"{HI_LABEL[hi]:>10}" + "".join(f"{100 * TEMP_COEF[hi][j]:+8.2f}" for j in range(6)))
    for sk in sorted({series_key(r) for r in rows}):
        rr = [r for r in rows if series_key(r) == sk]
        L += ["", "=" * 100, f"■ {series_name(sk)}", "=" * 100, "", "各次（換算到 30 °C；✗ = 不算數）"]
        for rid in sorted({r["run_id"] for r in rr}, key=lambda x: x[-15:]):
            r0 = next(r for r in rr if r["run_id"] == rid and int(r["joint"]) == 0)
            ok = all(int(r["eligible"]) for r in rr if r["run_id"] == rid)
            L.append(f"  {r0['day']} {r0['time'][:5]}  {'✓' if ok else '✗'}  {r0['reason']}")
        for hi in HIS:
            L.append(f"\n  {HI_LABEL[hi]} [{HI_UNIT[hi]}]   （T = 該指標用到的定速段平均溫度）")
            L.append(f"  {'日期 時間':<17}" + "".join(f"{'J' + str(j):>9}{'T':>6}" for j in range(6)))
            for rid in sorted({r["run_id"] for r in rr}, key=lambda x: x[-15:]):
                js = sorted([r for r in rr if r["run_id"] == rid], key=lambda r: int(r["joint"]))
                mark = "" if all(int(r["eligible"]) for r in js) else " ✗"
                L.append(f"  {js[0]['day'][5:]} {js[0]['time'][:5]}{mark:<6}" + "".join(
                    f"{_fmt(r[hi + '_30'], 3 if hi != 'B' else 2):>9}{_fmt(r[T_KEY[hi]], 1):>6}" for r in js))
        days = sorted({d["day"] for d in daily if d["series"] == sk})
        if days:
            L.append("\n每天的值（合格各次平均，換算到 30 °C）與基準")
            for hi in HIS:
                L.append(f"\n  {HI_LABEL[hi]} [{HI_UNIT[hi]}]" + ("" if JUDGE[hi] == tuple(range(6))
                                                                 else f"（判定只用 J{'、J'.join(map(str, JUDGE[hi]))}）"))
                L.append(f"  {'':<9}" + "".join(f"{d[5:]:>10}" for d in days)
                         + f"{'基準平均':>10}{'跨天CV':>8}{'同日CV':>8}{'MDC':>8}  MDC 種類")
                for j in range(6):
                    vals = {d["day"]: d for d in daily if d["series"] == sk and d["joint"] == j and d["hi"] == hi}
                    b = next((x for x in base if x["series"] == sk and x["joint"] == j and x["hi"] == hi), None)
                    if b is None:
                        continue
                    cells = "".join(f"{_fmt(vals[d]['value'], 3 if hi != 'B' else 2) + ('*' if vals[d]['n'] > 1 else ' '):>10}"
                                    if d in vals else f"{'—':>10}" for d in days)
                    pct = (lambda v: f"{100 * v / b['mean']:.1f}%" if math.isfinite(v) and b["mean"] else "—")
                    L.append(f"  J{j}{'' if j in JUDGE[hi] else '（記錄）':<7}{cells}{_fmt(b['mean'], 3):>10}"
                             f"{pct(b['s_day']):>8}{pct(b['s_w']):>8}{pct(b['mdc']):>8}  {b['kind']}（{b['n_days']} 天）")
                    for m in b["monitored"]:
                        L.append(f"      {m['day']}：和基準差 {100 * m['delta'] / b['mean']:+.1f}%"
                                 + ("  ← 超出 MDC" if m["out"] and j in JUDGE[hi] else ""))
            L.append("  * = 當天有 2 次以上，取平均；CV = 標準差 ÷ 基準平均")
        L.append("\n溫度係數檢查：用目前紀錄重新擬合（同一天裡的溫度變化；含冷機）")
        L.append(f"  {'':>10}" + "".join(f"{'J' + str(j):>16}" for j in range(6)))
        for hi in HIS:
            cells = ""
            for j in range(6):
                f = fits.get((sk, j, hi))
                if f is None:
                    cells += f"{'資料不夠':>16}"
                else:
                    flag = "!" if abs(f["k"] - TEMP_COEF[hi][j]) > 2 * f["sd"] else " "
                    cells += f"{100 * f['k']:+9.2f}±{100 * f['sd']:.2f}{flag}"
            L.append(f"  {HI_LABEL[hi]:>10}{cells}")
        L.append("  ! = 和上面用的 k 差超過 2 倍標準差（溫度和跑了多久一起變，冷卻測試後再決定要不要改）")
    return L


COL = dict(ink="#191919", ink2="#666666", grid="#e6e6e6", band="#d2d2d2", series="#257de0", crit="#dc3c3d",
           ramp=("#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac",
                 "#0f4a96", "#0e3d7e"))


def _setup_mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.sans-serif": ["Microsoft JhengHei", "Microsoft YaHei", "DejaVu Sans"],
                         "axes.unicode_minus": False, "font.size": 11, "axes.edgecolor": COL["ink2"],
                         "axes.labelcolor": COL["ink"], "xtick.color": COL["ink2"], "ytick.color": COL["ink2"]})
    return plt


def plot_trend(sk, rows, daily, base, out_png):
    """每軸 × 每個指標一格：每天的值（實心，誤差棒 = 標準誤）、合格各次（空心，同一個 x）、基準平均與 ± MDC。"""
    plt = _setup_mpl()
    import matplotlib.dates as mdates
    fig, axs = plt.subplots(len(HIS), 6, figsize=(21, 3.5 * len(HIS)), sharex=True)
    days = sorted({d["day"] for d in daily if d["series"] == sk})
    xs = [date.fromisoformat(d) for d in days]
    leg = {}                                    # 整張圖一個圖例：每種記號取第一個用到它的格子（判定用的是藍色）
    for c in range(6):
        for r_, hi in enumerate(HIS):
            ax = axs[r_, c]
            judged = c in JUDGE[hi]
            col = COL["series"] if judged else COL["ink2"]
            b = next((x for x in base if x["series"] == sk and x["joint"] == c and x["hi"] == hi), None)
            dd = [d for d in daily if d["series"] == sk and d["joint"] == c and d["hi"] == hi]
            runs = [r for r in rows if series_key(r) == sk and int(r["joint"]) == c and int(r["eligible"])
                    and math.isfinite(_fnum(r[f"{hi}_30"]))]
            if b is not None and math.isfinite(b["mean"]):
                leg.setdefault("基準平均", ax.axhline(b["mean"], color=COL["ink2"], lw=1.2, zorder=1))
                if math.isfinite(b["mdc"]):
                    lo, hi_ = b["mean"] - b["mdc"], b["mean"] + b["mdc"]
                    if b["kind"] == "基準":
                        leg.setdefault("± MDC", ax.axhspan(lo, hi_, color=COL["band"], zorder=0))
                    else:
                        for y in (lo, hi_):
                            h = ax.axhline(y, color=COL["ink2"], lw=1.0, ls=(0, (4, 3)), zorder=1)
                        leg.setdefault("± MDC 下限（基準不到 3 天）", h)
                    ax.text(0.02, 0.96, f"MDC ±{100 * b['mdc'] / b['mean']:.1f}%" + ("（下限）" if b["kind"] == "下限" else ""),
                            transform=ax.transAxes, va="top", fontsize=9.5, color=COL["ink"])
            # 疊放順序：誤差棒 < 各次（空心）< 每天（實心）。一天兩次時，標準誤剛好到兩次的值，
            # 誤差棒端點的短橫線（6 pt）藏在空心圈（約 8.5 pt）裡，不會疊成一團。
            h_run, = ax.plot([date.fromisoformat(r["day"]) for r in runs], [_fnum(r[f"{hi}_30"]) for r in runs],
                             "o", ms=7, mfc="white", mec=col, mew=1.5, zorder=3)
            if dd:
                dx = [date.fromisoformat(d["day"]) for d in dd]
                dy = [d["value"] for d in dd]
                h_eb = ax.errorbar(dx, dy, yerr=[d["se"] if math.isfinite(d["se"]) else 0.0 for d in dd], fmt="none",
                                   ecolor=col, elinewidth=2, capsize=3, capthick=2, zorder=2)
                h_day, = ax.plot(dx, dy, "o", ms=10, color=col, mec="white", mew=1.5, zorder=4)
                if judged:
                    leg.setdefault("每天（平均 ± 標準誤）", (h_eb, h_day))
            if judged and runs:
                leg.setdefault("各次", h_run)
            out = [m for m in (b["monitored"] if b else []) if m["out"] and judged]
            if out:
                h_out, = ax.plot([date.fromisoformat(m["day"]) for m in out], [m["value"] for m in out], "X", ms=11,
                                 color=COL["crit"], zorder=5)
                leg.setdefault("超出 MDC", h_out)
                for m in out:
                    ax.annotate("超出", (date.fromisoformat(m["day"]), m["value"]), textcoords="offset points",
                                xytext=(6, 6), fontsize=9, color=COL["ink"])
            vals = [d["value"] for d in dd] + ([b["mean"] - b["mdc"], b["mean"] + b["mdc"]]
                                               if b and math.isfinite(b["mdc"]) else [])
            if vals:
                m0 = b["mean"] if b and math.isfinite(b["mean"]) else np.mean(vals)
                h = max(max(abs(v - m0) for v in vals) * 1.35, 0.02 * abs(m0))      # 至少 ±2%，小變化不被放大
                ax.set_ylim(m0 - h, m0 + h)
            ax.set_title(f"J{c}  {HI_LABEL[hi]}" + ("" if judged else "（只記錄）"), loc="left", fontsize=12,
                         color=COL["ink"] if judged else COL["ink2"])
            if c == 0:
                ax.set_ylabel(f"{HI_LABEL[hi]} [{HI_UNIT[hi]}]")
            ax.grid(axis="y", color=COL["grid"], lw=0.8)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
    for ax in axs[-1]:
        ax.set_xticks(xs)
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%m/%d"))
        if xs:
            pad = timedelta(days=max(2, (xs[-1] - xs[0]).days * 0.08))
            ax.set_xlim(xs[0] - pad, xs[-1] + pad)
        if len(xs) > 8 or any((b - a).days < 0.18 * (xs[-1] - xs[0]).days for a, b in zip(xs, xs[1:])):   # 日期太近，字會疊在一起
            ax.tick_params(axis="x", labelrotation=45)
    order = ["各次", "每天（平均 ± 標準誤）", "基準平均", "± MDC", "± MDC 下限（基準不到 3 天）", "超出 MDC"]
    keys = [k for k in order if k in leg]
    if keys:
        fig.legend([leg[k] for k in keys], keys, loc="upper right", bbox_to_anchor=(0.995, 0.995), ncol=len(keys),
                   frameon=False, fontsize=10.5)
    fig.suptitle(f"健康指標（換算到 30 °C）：{series_name(sk)}", x=0.01, ha="left", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out_png, dpi=140)
    plt.close(fig)


def plot_curves(sk, rows, out_png):
    """摩擦曲線 (τ(+v) − τ(−v))/2：每天一條（合格各次平均，未換算溫度），顏色由淺到深 = 日期由早到晚。"""
    plt = _setup_mpl()
    rr = [r for r in rows if series_key(r) == sk and int(r["eligible"])]
    days = sorted({r["day"] for r in rr})
    if not days:
        return
    pick = np.linspace(0, len(COL["ramp"]) - 1, len(days)).round().astype(int) if len(days) > 1 else [6]
    fig, axs = plt.subplots(2, 3, figsize=(17, 9.5))
    for j, ax in enumerate(axs.flat):
        for k, d in enumerate(days):
            js = [r for r in rr if r["day"] == d and int(r["joint"]) == j]
            if not js:
                continue
            y = [_mean_finite([_fnum(r[f"tauf_{v:g}"]) for r in js]) for v in CURVE_SPEEDS]
            e = []
            for v in CURVE_SPEEDS:
                ses = [s for s in (_fnum(r[f"se_tauf_{v:g}"]) for r in js) if math.isfinite(s)]
                e.append(math.sqrt(sum(s * s for s in ses) / len(ses) / len(js)) if ses else 0.0)
            T = _mean_finite([_fnum(r["T_fit"]) for r in js])
            mm, dd_ = d[5:].split("-")
            ax.errorbar(CURVE_SPEEDS, y, yerr=e, fmt="o-", ms=6, lw=2, capsize=3, color=COL["ramp"][pick[k]],
                        mec="white", mew=1, label=f"{int(mm)}/{int(dd_)}（{len(js)} 次，{T:.1f} °C）")
        ax.set_xlim(0, max(CURVE_SPEEDS) * 1.05)
        ax.set_xticks([0, 0.05, 0.10, 0.15, 0.20])
        ax.set_title(f"J{j}", loc="left", fontsize=12)
        ax.set_xlabel("速度 |qd| [rad/s]")
        if j % 3 == 0:
            ax.set_ylabel("摩擦力矩 [N·m]")
        ax.grid(color=COL["grid"], lw=0.8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.legend(fontsize=9, frameon=False, loc="upper left")
    fig.suptitle(f"摩擦曲線 (τ(+v) - τ(-v))/2（未換算溫度）：{series_name(sk)}", x=0.01, ha="left", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(out_png, dpi=140)
    plt.close(fig)


# ============================================================
# 主流程
# ============================================================

def analyze(data_root, out_root, baseline_until=None, refresh=False, plot=True, now=None, log=print):
    """掃資料 → 算（或拿快取）→ 輸出到 out_root/health_<時間戳>/。回傳 (輸出資料夾, rows, daily, base, summary 各行)。"""
    now = now or datetime.now()
    runs = find_runs(data_root)
    if not runs:
        raise HealthDataError(f"{data_root} 的 data_* 裡找不到六軸定速 FULL（six_constvel_six_p*_full_*）")
    warmups, logs = find_warmups(data_root), log_times(data_root)
    cache, cache_src = ({}, None) if refresh else load_cache(out_root)
    k_axis_str = "/".join(f"{k:g}" for k in cf.K_AXIS)
    rows, n_new = [], 0
    for r in runs:
        notes = read_notes(r["day_dir"])
        st = os.stat(r["path"])
        raw = cache.get(cache_key(r["run_id"], st.st_size, st.st_mtime, k_axis_str))
        if raw is None:
            log(f"  計算 {r['run_id']} …")
            raw = run_indicators(r["path"])
            n_new += 1
        ok, why = eligibility(r, warmups, logs, notes)
        rows += make_rows(r, raw, ok, why, notes)
    daily = daily_table(rows)
    base = baseline_table(daily, baseline_until)
    fits = {}
    for sk in {series_key(r) for r in rows}:
        for j in range(6):
            for hi in HIS:
                fits[(sk, j, hi)] = fit_temp_coef(rows, sk, j, hi)
    out_dir = os.path.join(out_root, f"health_{now:%Y%m%d_%H%M%S}")
    os.makedirs(out_dir, exist_ok=False)
    write_csv(os.path.join(out_dir, "health_record.csv"), rows, RUN_COLS + RAW_COLS + COMP_COLS + CURVE_COLS + META_COLS)
    write_csv(os.path.join(out_dir, "health_daily.csv"),
              [dict(d, robot=d["series"][0], payload_kg=d["series"][1], hi=HI_LABEL[d["hi"]]) for d in daily],
              ["robot", "payload_kg", "day", "joint", "hi", "value", "se", "n", "sd_runs", "T"])
    write_csv(os.path.join(out_dir, "health_baseline.csv"),
              [dict(b, robot=b["series"][0], payload_kg=b["series"][1], hi=HI_LABEL[b["hi"]],
                    judged=int(b["joint"] in JUDGE[b["hi"]]), base_days=" ".join(b["base_days"]),
                    mdc_pct=100 * b["mdc"] / b["mean"] if b["mean"] else NAN,
                    monitored=" ".join(f"{m['day']}:{100 * m['delta'] / b['mean']:+.2f}%{'!' if m['out'] else ''}"
                                       for m in b["monitored"])) for b in base],
              ["robot", "payload_kg", "joint", "hi", "judged", "n_days", "mean", "s_day", "s_w", "dof_w", "mdc",
               "mdc_pct", "kind", "base_days", "monitored"])
    info = dict(now=now.strftime("%Y-%m-%d %H:%M"), data_root=data_root, n_runs=len(runs), n_new=n_new,
                n_cached=len(runs) - n_new, baseline_until=baseline_until)
    lines = summary_lines(rows, daily, base, fits, info)
    if cache_src:
        lines.insert(2, f"快取：{cache_src}")
    with open(os.path.join(out_dir, "summary.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    if plot:
        for sk in sorted({series_key(r) for r in rows}):
            plot_trend(sk, rows, daily, base, os.path.join(out_dir, f"hi_trend_{series_slug(sk)}.png"))
            plot_curves(sk, rows, os.path.join(out_dir, f"friction_curve_{series_slug(sk)}.png"))
    return out_dir, rows, daily, base, lines


def main(argv=None):
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description="UR5 健康指標：六軸定速 FULL → 指標、紀錄、基準與趨勢圖（不連線）")
    ap.add_argument("--data-root", default=None, help="上機資料根目錄（裡面是 data_MMDD 資料夾）")
    ap.add_argument("--out-root", default=None, help="輸出根目錄（預設 <data-root>\\health）")
    ap.add_argument("--baseline-until", default=None, help="YYYYMMDD：這天以前（含）當基準，之後的天和基準比")
    ap.add_argument("--refresh", action="store_true", help="不用上次的快取，全部重算")
    ap.add_argument("--no-plot", action="store_true", help="不畫圖")
    a = ap.parse_args(argv)
    data_root = a.data_root or default_data_root()
    out_root = a.out_root or os.path.join(data_root, "health")
    until = None
    if a.baseline_until:
        try:
            until = datetime.strptime(a.baseline_until, "%Y%m%d").date().isoformat()
        except ValueError:
            print(f"[錯誤] --baseline-until 要寫成 YYYYMMDD，收到 {a.baseline_until!r}")
            return 2
    try:
        out_dir, _, _, _, lines = analyze(data_root, out_root, until, a.refresh, not a.no_plot)
    except HealthDataError as e:
        print(f"[錯誤] {e}")
        return 1
    print("\n".join(lines))
    print(f"\n輸出：{out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
