# -*- coding: utf-8 -*-
"""
每個速度的摩擦對溫度多敏感、跨天多穩（離線，只讀 health_index.py 輸出的 health_record.csv）
=====================================================================================

不連線、不動手臂。

★ 為什麼做
   Bittencourt 2011（IFAC，ABB IRB 6620）：磨耗先出現在低速區；要在「磨耗看得到、溫度影響又小」的速度看摩擦。
   Madsen 2020（UR5e）：溫度只影響黏滯摩擦。這裡用我們自己的九檔速度檢查這兩件事在 UR5 CB3 上成不成立。

★ 怎麼算
   - 溫度敏感度 k(v)：ln τ_f(v) = k·(T − 30) + 每天各自的截距，用全部紀錄（含 11/26 冷機那次）。誤差棒 ±1 標準差。
   - 沒換算溫度的 τ_f(v)：只用算數的（暖機後）紀錄；跨天 MDC 的算法同 health_index：
     t(0.975, n−1)·s·√(1 + 1/n)，s = 每天平均的標準差，除以平均後用 %。

★ 限制
   同一天內溫度和「跑了多久」一起上升，k 分不開這兩件事；速度是看過資料才挑的，天數少，MDC 本身也不準。

★ 用法（在 repo 根目錄）
   python analysis/health/speed_temp_sensitivity.py            # 自動抓最新的 health_record.csv
   輸出：<health 資料夾>\\speed_temp_<時間戳>\\ speed_temp.csv、speed_temp_sensitivity.png
"""

import argparse
import glob
import math
import os
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SPEEDS = (0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.16, 0.20)
T_REF_C = 30.0
T975 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262}


def temp_sensitivity(g, col):
    """共同斜率＋每天各自截距 → (k, k 的標準差) [%/°C]；資料不夠回傳 NaN。"""
    g = g[[col, "T_fit", "day"]].dropna()
    g = g[g[col] > 0]
    if len(g) < 3:
        return math.nan, math.nan
    y = np.log(g[col].to_numpy(float))
    X = np.column_stack([g["T_fit"].to_numpy(float) - T_REF_C, pd.get_dummies(g["day"]).to_numpy(float)])
    b, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    dof = len(y) - rank
    if dof < 1:
        return math.nan, math.nan
    r = y - X @ b
    return 100 * b[0], 100 * math.sqrt(float(r @ r) / dof * np.linalg.pinv(X.T @ X)[0, 0])


def cross_day_mdc(g, col):
    """每天平均的跨天 MDC [%]；不到 3 天回傳 NaN。"""
    m = g.groupby("day")[col].mean().dropna()
    n = len(m)
    if n < 3 or n - 1 not in T975:
        return math.nan
    return 100 * T975[n - 1] * m.std(ddof=1) * math.sqrt(1 + 1 / n) / m.mean()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--health-root", default=r"F:\cluade_code\ur5\health")
    a = ap.parse_args()
    recs = sorted(glob.glob(os.path.join(a.health_root, "health_*", "health_record.csv")))
    if not recs:
        raise SystemExit(f"{a.health_root} 找不到 health_record.csv，先跑 health_index.py")
    d = pd.read_csv(recs[-1], encoding="utf-8-sig")
    if d[["robot", "payload_kg"]].drop_duplicates().shape[0] != 1:
        raise SystemExit("紀錄裡有不同手臂或負載，不能混在一起算")
    ok = d[d["eligible"] == 1]
    out = os.path.join(a.health_root, f"speed_temp_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out, exist_ok=True)

    rows = []
    for j in range(6):
        for v in SPEEDS:
            c = f"tauf_{v:g}"
            k, sd = temp_sensitivity(d[d["joint"] == j], c)
            rows.append(dict(joint=j, speed=v, k_pct_per_degC=k, k_sd=sd,
                             mdc_raw_pct=cross_day_mdc(ok[ok["joint"] == j], c)))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(out, "speed_temp.csv"), index=False, encoding="utf-8-sig")

    print(f"來源 {recs[-1]}\n{d['run_id'].nunique()} 次、{d['day'].nunique()} 天（算數 {ok['run_id'].nunique()} 次）")
    print("\n溫度敏感度 k [%/°C]")
    print(t.pivot(index="speed", columns="joint", values="k_pct_per_degC").round(2).to_string())
    print("\n沒換算溫度的 τ_f 跨天 MDC [%]")
    print(t.pivot(index="speed", columns="joint", values="mdc_raw_pct").round(2).to_string())
    print("\n現行指標（換算到 30 °C）跨天 MDC [%]")
    for hi in ("tau02_30", "Tc_30", "B_30", "tau20_30"):
        print(f"  {hi:9}" + "".join(f"{cross_day_mdc(ok[ok['joint'] == j], hi):8.2f}" for j in range(6)))

    fig, axs = plt.subplots(2, 3, figsize=(13, 7.5), sharex=True, sharey=True)
    for j, ax in enumerate(axs.flat):
        g = t[t["joint"] == j]
        ax.axhline(0, color="0.5", lw=1)
        ax.errorbar(g["speed"], g["k_pct_per_degC"], yerr=g["k_sd"], fmt="o-", color="#1f5fa8", ms=6, lw=1.8, capsize=3)
        ax.set_xscale("log")
        ax.set_xticks([0.005, 0.01, 0.02, 0.05, 0.1, 0.2], ["0.005", "0.01", "0.02", "0.05", "0.1", "0.2"])
        ax.minorticks_off()
        ax.set_title(f"J{j}", fontsize=14)
        ax.grid(alpha=0.25)
        ax.tick_params(labelsize=11)
    for ax in axs[1]:
        ax.set_xlabel("Joint speed (rad/s)", fontsize=12)
    for ax in axs[:, 0]:
        ax.set_ylabel("Friction change (%/°C)", fontsize=12)
    fig.suptitle("Temperature sensitivity of friction at each speed", fontsize=15)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "speed_temp_sensitivity.png"), dpi=150)
    print(f"\n輸出 {out}")


if __name__ == "__main__":
    main()
