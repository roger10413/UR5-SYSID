"""
每一軸各自要多久才到暖機標準（溫升速率 < 0.3 °C/10 分）

讀 WARMUP 裡 six_warmup_full_* 的 summary.txt（每批的結束時刻與六軸溫度）。每軸列三種時間 [分]：
  first ：程式用的 3 批速率第一次 < 0.3（單批溫度會抖，偏早）
  stay  ：從這一批起到結束都 < 0.3（沒有就是 —，偏晚）
  fit   ：溫度擬合 T = Tinf − A·exp(−t/tau)（去掉開頭 t0 分），曲線的速率降到 0.3 的時間；
          t0 用 15、20、25、30 分各擬合一次，列中位數（最小～最大）。超過實際長度就是外推，標 *。

用法：python analysis/1228/warmup_time_per_joint.py <data_MMDD> [...]
"""
import glob
import os
import sys

import numpy as np
from scipy.optimize import curve_fit

RATE = 0.3                    # °C/10 分，同 ur5_six_axis_warmup.TEMP_RATE_MAX
T0S = (15, 20, 25, 30)


def read(p):
    rows = [ln.split(",") for ln in open(p, encoding="utf-8") if ln.strip()[:1].isdigit() and ln.count(",") >= 25]
    a = np.array([[float(x) for x in r[:26]] for r in rows])
    return a[:, 1], a[:, 14:20], a[:, 20:26]


def f(t, Tinf, A, tau):
    return Tinf - A * np.exp(-t / tau)


def fit_time(t, T, t0):
    k = t >= t0
    p, _ = curve_fit(f, t[k], T[k], p0=(T[-1] + 1, T[-1] - T[0], 40), maxfev=20000)
    r = np.sqrt(np.mean((T[k] - f(t[k], *p)) ** 2))
    return p[2] * np.log(10 * p[1] / (p[2] * RATE)), p[0], p[2], r


for d in sys.argv[1:]:
    for p in sorted(glob.glob(os.path.join(d, "WARMUP", "six_warmup_full_*", "summary.txt"))):
        t, T, R = read(p)
        print(f"== {os.path.basename(os.path.dirname(p))}  {len(t)} 批 {t[-1]:.0f} 分")
        for j in range(6):
            ok = np.abs(R[:, j]) < RATE
            first = t[np.argmax(ok)] if ok.any() else None
            bad = np.where(~ok)[0].max()
            stay = t[bad + 1] if bad + 1 < len(t) else None
            x = np.array([fit_time(t, T[:, j], t0) for t0 in T0S])
            m = np.median(x, axis=0)
            fm = lambda v: "   —" if v is None else f"{v:4.0f}"
            print(f"J{j} 開始 {T[0, j]:.1f} 停 {T[-1, j]:.1f} | first {fm(first)} stay {fm(stay)} | fit {m[0]:4.0f}"
                  f"{'*' if m[0] > t[-1] else ' '}（{x[:, 0].min():.0f}～{x[:, 0].max():.0f}） Tinf {m[1]:.1f} tau {m[2]:.0f} rms {m[3]:.3f}")