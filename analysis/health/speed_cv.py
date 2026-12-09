# -*- coding: utf-8 -*-
"""各速度檔摩擦力矩 τ_f(v) 的重複性、溫度敏感度與跨天差：選健康指標的速度用。

讀 health_index.py 最新一次輸出的 health_record.csv（自動找 <data-root>\\health\\health_*\\），不重算原始 CSV。
τ_f(v) = (τ(+v) − τ(−v)) / 2，未換算溫度；每次用自己的 T_low（低速定速段的平均關節溫度）當溫度。

每個速度、每軸算：
  1. 同一天重複的 CV：合格（熱機）各次換算到 30 °C（用第 2 項的 k_v）後，同一天內的合併標準差 s_w ÷ 平均；也輸出未換算的 cv_raw。
  2. 溫度係數 k_v [%/°C]：全部 6 次（含 11/26 冷機那次，溫度槓桿才夠），τ_f = a_天 + b·T，各天有自己的截距；k = b ÷ 平均。
     注意：溫度和「跑了多久」混在一起（冷卻測試後再重估）。
  3. 換算到 30 °C 後的跨天差：熱機各次，用 k_v 換算，(11/30 平均 − 11/26 平均) ÷ 平均。
  4. MDC 下限 = 1.96·√2·s_w ÷ 平均（和 health_index.py 的下限同一個定義）。
用法：python analysis/health/speed_cv.py [--data-root F:\\cluade_code\\ur5]
"""
import argparse
import csv
import glob
import os
import sys
from datetime import datetime

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
SPEEDS = (0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.16, 0.2)
JOINTS = range(6)


def latest_record(data_root):
    files = sorted(glob.glob(os.path.join(data_root, "health", "health_*", "health_record.csv")))
    if not files:
        sys.exit(f"找不到 health_record.csv（{data_root}\\health\\health_*），先跑 health_index.py")
    return files[-1]


def fnum(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else np.nan
    except (TypeError, ValueError):
        return np.nan


def stats(rows):
    """回傳 {(j, v): dict(cv, mdc, k, k_se, dday, mean, n_ok)}，百分比。"""
    out = {}
    for j in JOINTS:
        rj = [r for r in rows if int(r["joint"]) == j]
        for v in SPEEDS:
            col = f"tauf_{v:g}"
            allp = [(r["day"], fnum(r["T_low"]), fnum(r[col]), r["eligible"] == "1") for r in rj]
            allp = [p for p in allp if np.isfinite(p[1]) and np.isfinite(p[2])]
            ok = [p for p in allp if p[3]]
            days = sorted({p[0] for p in ok})
            m = np.mean([p[2] for p in ok])
            # 2. 溫度係數：各天截距 + 共同斜率（全部次數）
            alld = sorted({p[0] for p in allp})
            X = np.array([[1.0 if p[0] == d else 0.0 for d in alld] + [p[1]] for p in allp])
            y = np.array([p[2] for p in allp])
            c, res, *_ = np.linalg.lstsq(X, y, rcond=None)
            dof = len(y) - X.shape[1]
            s2 = float(np.sum((y - X @ c) ** 2) / dof) if dof > 0 else np.nan
            b_se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[-1, -1]) if dof > 0 else np.nan
            k = c[-1] / m
            # 1. 同日合併標準差（換算後；另算未換算的）
            def pooled_sd(f):
                num = den = 0.0
                for d in days:
                    yy = np.array([f(p) for p in ok if p[0] == d])
                    if len(yy) > 1:
                        num += (len(yy) - 1) * yy.var(ddof=1)
                        den += len(yy) - 1
                return np.sqrt(num / den) if den else np.nan
            sw = pooled_sd(lambda p: p[2] / (1 + k * (p[1] - 30.0)))
            sw_raw = pooled_sd(lambda p: p[2])
            # 3. 換算後跨天差
            comp = {d: np.mean([p[2] / (1 + k * (p[1] - 30.0)) for p in ok if p[0] == d]) for d in days}
            dday = (comp[days[-1]] - comp[days[0]]) / m * 100 if len(days) > 1 else np.nan
            out[(j, v)] = dict(mean=m, cv=sw / m * 100, cv_raw=sw_raw / m * 100, mdc=1.96 * np.sqrt(2) * sw / m * 100,
                               k=k * 100, k_se=b_se / m * 100, dday=dday, n_ok=len(ok), n_all=len(allp))
    return out


def plot(st, out_png):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["Microsoft JhengHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 12
    rows = (("cv", "同一天重複 CV（30 °C）[%]", None), ("k", "溫度係數 [%/°C]", "k_se"), ("dday", "換算後 11/30 - 11/26 [%]", None))
    fig, ax = plt.subplots(3, 6, figsize=(20, 9.5), sharex=True, sharey="row")   # 同一列同刻度，各軸大小可直接比
    x = np.array(SPEEDS)
    for r, (key, lab, err) in enumerate(rows):
        for j in JOINTS:
            a = ax[r, j]
            y = np.array([st[(j, v)][key] for v in SPEEDS])
            e = np.array([st[(j, v)][err] for v in SPEEDS]) if err else None
            a.errorbar(x, y, yerr=e, fmt="o-", color="#2a6fdb", ms=6, lw=1.8, capsize=3)
            for v_mark in (0.02,):
                a.axvline(v_mark, color="#d9771e", lw=1, ls="--")
            a.axvspan(0.05, 0.2, color="#999999", alpha=0.12, lw=0)
            if key != "cv":
                a.axhline(0, color="#333333", lw=0.8)
            a.set_xscale("log")
            a.grid(alpha=0.25, which="both")
            if r == 0:
                a.set_title(f"J{j}")
            if j == 0:
                a.set_ylabel(lab)
            if r == 2:
                a.set_xlabel("速度 [rad/s]")
                a.set_xticks([0.005, 0.01, 0.02, 0.05, 0.1, 0.2])
                a.set_xticklabels(["0.005", "0.01", "0.02", "0.05", "0.1", "0.2"], rotation=45)
    ax[0, 0].set_ylim(0, 1.08 * max(st[(j, v)]["cv"] for j in JOINTS for v in SPEEDS))   # 共用刻度，要容得下最大的（J5）
    fig.text(0.01, 0.005, "橘色虛線：目前的 τ_f(0.02)；灰底：Tc、B 回歸用的 0.05～0.20。溫度係數的誤差棒是 ±1 標準誤。",
             fontsize=11, color="#333333")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(out_png, dpi=140)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-root", default=r"F:\cluade_code\ur5")
    a = ap.parse_args()
    src = latest_record(a.data_root)
    with open(src, encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    st = stats(rows)
    out = os.path.join(a.data_root, "health", f"speed_cv_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "speed_cv.csv"), "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["joint", "speed", "mean_Nm", "cv_same_day_pct", "cv_raw_pct", "mdc_lower_pct", "k_pct_per_C", "k_se", "cross_day_pct", "n_ok", "n_all"])
        for (j, v), s in sorted(st.items()):
            w.writerow([j, v, f"{s['mean']:.4f}", f"{s['cv']:.3f}", f"{s['cv_raw']:.3f}", f"{s['mdc']:.3f}", f"{s['k']:.3f}", f"{s['k_se']:.3f}",
                        f"{s['dday']:.3f}", s["n_ok"], s["n_all"]])
    print(f"來源：{src}")
    for key, name in (("cv", "同一天重複 CV，換算後 [%]"), ("cv_raw", "同一天重複 CV，未換算 [%]"), ("k", "溫度係數 [%/°C]"), ("dday", "換算後跨天差 [%]")):
        print(f"\n== {name}")
        print("   v     " + "".join(f"{'J' + str(j):>8s}" for j in JOINTS))
        for v in SPEEDS:
            print(f"   {v:<6g}" + "".join(f"{st[(j, v)][key]:8.2f}" for j in JOINTS))
    print("\n== 溫度係數標準誤 [%/°C]")
    for v in SPEEDS:
        print(f"   {v:<6g}" + "".join(f"{st[(j, v)]['k_se']:8.2f}" for j in JOINTS))
    print(f"\n   每格用的次數：熱機 {st[(0, 0.02)]['n_ok']}、全部 {st[(0, 0.02)]['n_all']}")
    plot(st, os.path.join(out, "speed_cv_compare.png"))
    print("輸出：", out)


if __name__ == "__main__":
    main()
