"""12/9 報告用圖（11/30 取放情境第一次上機）。

圖 1：B、Tc、關節溫度對時間（J0、J1、J2、J5 各一欄）：暖機 6 批、六軸定速 FULL × 2、取放 FULL × 2。
      所有資料只用「0.05 以上、取放也有的速度檔」，同一組速度才能比（摩擦曲線是彎的，B 隨速度範圍變）。
圖 2：摩擦曲線 τ_f(v) = (τ(+v) − τ(−v)) / 2，六軸定速與取放的定速段放在同一張（同一個找定速段的函式）。
      誤差棒 = 同一速度先升、後降兩段之間的差 / 2。
輸出：F:\\cluade_code\\ur5\\analysis_1130\\w1209_fig*.png，並印出表格數字。
"""
import os, sys, glob, json
from datetime import datetime
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "robot")); sys.path.insert(0, HERE)
import ur5_pick_place_ident as pp  # noqa: E402
import ur5_six_axis_ident as six  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # 分析函式（analysis/lib）
import constvel_fit as cf  # noqa: E402
import pick_place_fit as ppf  # noqa: E402
from pick_place_1130 import fit_range  # noqa: E402

plt.rcParams["font.sans-serif"] = ["Microsoft JhengHei", "Microsoft YaHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
D = r"F:\cluade_code\ur5\data_1130"
OUT = r"F:\cluade_code\ur5\analysis_1130"; os.makedirs(OUT, exist_ok=True)
SIXQ = six.POSES["SIX"]["q_deg"]
# 11/30 上機用的站點（robot/ur5_pick_place_ident.py 12/10 起改成機台上下料的新站點，分析 11/30 資料要固定用這組）
STATIONS_1130 = {"A": (160.0, -84.63, 58.94, -64.31, -90.0, -15.0),
                 "B": (200.0, -103.62, 76.29, -62.67, -90.0, 15.0)}
WP = pp.transfer_windows(stations=STATIONS_1130)
WS = six.window_bounds(SIXQ)
JOINTS = (0, 1, 2, 5)
C = dict(warm="#9e9e9e", six="#1f77b4", pick="#ff7f0e")


def t_start(path):
    s = os.path.basename(os.path.dirname(path))[-15:]
    return datetime.strptime(s, "%Y%m%d_%H%M%S")


def runs():
    R = []
    for f in sorted(glob.glob(os.path.join(D, "WARMUP", "six_warmup_*", "block_*.csv"))):
        R.append(dict(kind="warm", path=f))
    for f in sorted(glob.glob(os.path.join(D, "SIX", "six_constvel_six_p130_full_*", "six_constvel_*.csv"))):
        R.append(dict(kind="six", path=f))
    for f in sorted(glob.glob(os.path.join(D, "PICK", "pick_place_p130_full_*", "*.csv"))):
        R.append(dict(kind="pick", path=f))
    for r in R:
        df = pd.read_csv(r["path"], usecols=["timestamp"] + [f"joint_temp_{j}" for j in range(6)])
        t0 = t_start(r["path"])
        if r["kind"] == "warm":            # 同一個資料夾的批：用 warmup_history 的分鐘數
            h = json.load(open(os.path.join(os.path.dirname(r["path"]), "warmup_history.json"), encoding="utf-8"))
            k = int(os.path.basename(r["path"])[6:8])
            t_end = h["history"][k - 1]["t_min"]
            dur = (df.timestamp.iloc[-1] - df.timestamp.iloc[0]) / 60
            r["t"] = t0.hour * 60 + t0.minute + t0.second / 60 + t_end - dur / 2
        else:
            r["t"] = t0.hour * 60 + t0.minute + t0.second / 60 + (df.timestamp.iloc[-1] - df.timestamp.iloc[0]) / 120
        r["T"] = [float(df[f"joint_temp_{j}"].mean()) for j in range(6)]
    return sorted(R, key=lambda r: r["t"])


def levels_for(j, base, picks):
    segs = picks[0]["res"][j]["segments"]
    vmin, vmax = min(abs(s["qd_mean"]) for s in segs), max(abs(s["qd_mean"]) for s in segs)
    return [v for v in base if vmin - 1e-3 <= v <= vmax + 1e-3]


def curve_points(df, j, window):
    """τ_f(v)：同一目標速度的正、反段配對；回傳 [(|v|, τ_f, 誤差)]。"""
    segs = ppf.plateau_segments(df, j, window)
    by = {}
    for s in segs:
        by.setdefault((round(abs(s["v"]), 4), s["d"]), []).append(s)
    pts = []
    for (v, d), sp in by.items():
        if d < 0 or (v, -1) not in by:
            continue
        sn = by[(v, -1)]
        tp, tn = [s["tau_mean"] for s in sp], [s["tau_mean"] for s in sn]
        vv = 0.5 * (np.mean([s["qd_mean"] for s in sp]) - np.mean([s["qd_mean"] for s in sn]))
        f = [0.5 * (a - b) for a, b in zip(tp, tn)]
        pts.append((vv, float(np.mean(f)), 0.5 * (max(f) - min(f)) if len(f) > 1 else 0.0))
    return sorted(pts)


if __name__ == "__main__":
    R = runs()
    picks = [r for r in R if r["kind"] == "pick"]
    for r in picks:
        r["res"] = ppf.analyze_transfer(r["path"], WP)
    base = [0.05, 0.08, 0.12, 0.16, 0.20]
    lv = {j: levels_for(j, base, picks) for j in JOINTS}
    for r in R:
        r["B"], r["sB"], r["Tc"] = {}, {}, {}
        for j in JOINTS:
            if r["kind"] == "pick":
                a = fit_range(r["res"][j]["segments"], min(lv[j]) - 0.005, max(lv[j]) + 0.005)
                r["B"][j], r["sB"][j], r["Tc"][j] = a["B"], a["sd_B"], a["Tc"]
            else:
                w = cf.analyze_constvel(r["path"], center_deg=SIXQ, speeds=lv[j], joints=[j])[j]
                r["B"][j], r["sB"][j], r["Tc"][j] = w["B"], w["sd_B"], w["Tc"]

    print("時間序列（每軸只用 0.05 以上、取放也有的速度檔）")
    print("   " + "  ".join(f"J{j} {min(lv[j]):.2f}～{max(lv[j]):.2f}" for j in JOINTS))
    for r in R:
        hh = f"{int(r['t'] // 60):02d}:{int(r['t'] % 60):02d}"
        print(f"   {hh} {r['kind']:5s} " + "  ".join(f"J{j} {r['B'][j]:6.2f}±{r['sB'][j]:.2f} Tc {r['Tc'][j]:.2f}" for j in JOINTS)
              + "  T " + " ".join(f"{r['T'][j]:.1f}" for j in JOINTS))

    # ---------- 圖 1 ----------
    fig, ax = plt.subplots(3, 4, figsize=(15, 9), sharex=True)
    lab = dict(warm="暖機批（六軸定速 0.05～0.20）", six="六軸定速 FULL", pick="取放 FULL")
    for c, j in enumerate(JOINTS):
        for kind in ("warm", "six", "pick"):
            rr = [r for r in R if r["kind"] == kind]
            t = [r["t"] for r in rr]
            ax[0, c].errorbar(t, [r["B"][j] for r in rr], yerr=[r["sB"][j] for r in rr], fmt="o", color=C[kind],
                              capsize=3, ms=6, label=lab[kind])
            ax[1, c].plot(t, [r["Tc"][j] for r in rr], "o", color=C[kind], ms=6)
            ax[2, c].plot(t, [r["T"][j] for r in rr], "o", color=C[kind], ms=6)
        ax[0, c].set_title(f"J{j}（{min(lv[j]):.2f}～{max(lv[j]):.2f} rad/s）")
        lo, hi = ax[1, c].get_ylim(); m = 0.5 * (lo + hi); h = max(hi - lo, 0.1 * m) / 2   # Tc 軸至少 ±5%
        ax[1, c].set_ylim(m - h, m + h)
        ax[2, c].set_xlabel("時間（11/30）")
    ax[0, 0].set_ylabel("B [N·m·s/rad]"); ax[1, 0].set_ylabel("Tc [N·m]"); ax[2, 0].set_ylabel("關節溫度 [°C]")
    ticks = np.arange(13 * 60 + 30, 14 * 60 + 50, 10)
    for a in ax[2]:
        a.set_xticks(ticks); a.set_xticklabels([f"{int(x // 60)}:{int(x % 60):02d}" for x in ticks], rotation=45)
    ax[0, 0].legend(fontsize=9, loc="upper right")
    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "w1209_fig1_friction_time.png"), dpi=130); plt.close(fig)

    # ---------- 圖 2 ----------
    fig, ax = plt.subplots(1, 4, figsize=(16, 4.6))
    sixes = [r for r in R if r["kind"] == "six"]
    shade = {0: 1.0, 1: 0.55}
    for c, j in enumerate(JOINTS):
        for kind, rr, win in (("six", sixes, WS[j]), ("pick", picks, WP[j])):
            for k, r in enumerate(rr):
                df = pd.read_csv(r["path"])
                pts = np.array(curve_points(df, j, win))
                hh = f"{int(r['t'] // 60)}:{int(r['t'] % 60):02d}"
                ax[c].errorbar(pts[:, 0], pts[:, 1], yerr=pts[:, 2], fmt="o-" if kind == "six" else "s--",
                               color=C[kind], alpha=shade[k], capsize=2, ms=4, lw=1,
                               label=f"{'六軸定速' if kind == 'six' else '取放'} {hh}")
        ax[c].set_title(f"J{j}"); ax[c].set_xlabel("速度 |qd| [rad/s]"); ax[c].grid(alpha=0.3)
    ax[0].set_ylabel("摩擦力矩 (τ(+v) - τ(-v))/2 [N·m]")
    ax[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "w1209_fig2_friction_curve.png"), dpi=130); plt.close(fig)
    print("圖已存：", OUT)
