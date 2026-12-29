"""
冷機開始的暖機：各天第一場 FULL 暖機的溫度擬合 T = Teq − (Teq − T0)·exp(−t/τ)，J0～J2。

只取暖機開始後 120 分鐘內的資料（暖機＋接著的六軸 FULL、短量測）。同一天後面有冷卻測試時，
warmup_thermal_1210.py 會把降溫也算進同一場次，擬合會失準（12/28 殘差約 1 °C），所以另外限制範圍。
用法：python analysis/1228/warmup_cold_start_fit.py 1217 1224 1228
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "1210"))
import warmup_thermal_1210 as w  # noqa: E402

LIMIT_MIN = 120.0


def one_day(day):
    day_dir = os.path.join(w.DATA, f"data_{day}")
    s = w.sessions(day_dir)[0]
    stop = float(s["hist"][-1]["t_min"])
    tt, TT, _ = w.timeline(day_dir)
    t = np.array([(x - s["start"]).total_seconds() / 60.0 for x in tt])
    k = (t >= 0) & (t <= LIMIT_MIN)
    lines = [f"{day}：{len(s['hist'])} 批、{stop:.1f} 分停止，資料到 {t[k].max():.0f} 分"]
    for j in range(3):
        f = w.fit_exp(t[k], TT[k, j])
        if f is None:
            lines.append(f"   J{j} 擬合失敗")
            continue
        gap = f["teq"] - w.fexp(stop, f["teq"], f["t0"], f["tau"])
        lines.append(f"   J{j}  τ {f['tau']:.1f} 分  平衡 {f['teq']:.2f} °C  停止時離平衡 {gap:.2f} °C  殘差 rms {f['rms']:.2f} °C")
    return "\n".join(lines)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("用法：python analysis/1228/warmup_cold_start_fit.py <MMDD> [<MMDD> ...]")
    with ProcessPoolExecutor(3) as ex:
        print("\n".join(ex.map(one_day, sys.argv[1:])))
