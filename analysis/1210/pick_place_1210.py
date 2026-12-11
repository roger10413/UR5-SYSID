"""12/10 新取放（機台上下料，六軸都動）第一次上機：動作檢查、取放的摩擦、和同一天的六軸定速 FULL 比較。

資料：F:\\cluade_code\\ur5\\data_1210\\{PICK,SIX,WARMUP}（雲端 UR5_Data/PICK、SIX、WARMUP）
1. run_check（動作檢查）：開頭「從目前位置移到 A 上方」那段 movej 先剪掉再檢查 ——
   從 SIX 出發時，那段會整段掃過 J2、J3 的窗口，被當成多一次搬運（12/10 QUICK 的 J2、J3 FAIL 就是這個）。
2. 上機的 program.script 和目前程式產生的是否相同。
3. 取放 FULL 的搬運段摩擦（剪掉開頭那段後重算）。
4. 取放 vs 六軸 FULL：每軸只用兩者都有的速度範圍，各自回歸 B、Tc（六軸用 analyze_constvel 指定速度檔，
   取放用同一個範圍內的定速段）。每次取放用前後兩次六軸對時間線性內插到取放的時間中點再比；
   沒被夾住的（取放 #1 後面接午餐）只和前一次六軸比，不列入平均。姿態不同（取放是兩站之間、六軸是 SIX），
   重力負載不同，Tc、B 不一定要相等；這裡看差多少、跨次是否穩定。圖存在 data_1210/analysis/。
"""
import glob
import os
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "robot"))
import ur5_pick_place_ident as pp  # noqa: E402
import ur5_six_axis_ident as six  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # 分析函式（analysis/lib）
import constvel_fit as cf  # noqa: E402
import pick_place_fit as ppf  # noqa: E402

D = r"F:\cluade_code\ur5\data_1210"
SIXQ = six.POSES["SIX"]["q_deg"]
W = pp.transfer_windows()          # 12/10 用的就是目前的預設站點（第 2 段會確認 program.script 相同）
STAGE_OF = lambda p: "QUICK" if "_quick_" in p else ("MID" if "_mid_" in p else "FULL")
hhmm = lambda p: os.path.basename(os.path.dirname(p))[-6:-2]


def csvs(sub, pattern):
    out = []
    for d in sorted(glob.glob(os.path.join(D, sub, pattern))):
        f = os.path.join(d, os.path.basename(d) + ".csv")
        if os.path.isfile(f):
            out.append(f)
    return out


trim_approach = ppf.trim_approach   # 剪掉開頭移到 A 上方那段（12/10 起程式本身也這樣做）


def fit_range(segs, lo, hi):
    """取放定速段：只留 lo ≤ |qd| ≤ hi，正反方向各自回歸再合併（同 analyze_transfer）。"""
    sp = [s for s in segs if s["d"] > 0 and lo <= abs(s["qd_mean"]) <= hi]
    sn = [s for s in segs if s["d"] < 0 and lo <= abs(s["qd_mean"]) <= hi]
    if len(sp) < 3 or len(sn) < 3:
        return None
    bp, cp, sbp, scp, _ = ppf._fit_direction(sp, +1)
    bn, cn, sbn, scn, _ = ppf._fit_direction(sn, -1)
    return dict(B=0.5 * (bp + bn), sd_B=0.5 * np.hypot(sbp, sbn), Tc=0.5 * (cp + cn), sd_Tc=0.5 * np.hypot(scp, scn),
                n=(len(sp), len(sn)))


def mean_temp(path_or_df, j):
    import pandas as pd
    df = pd.read_csv(path_or_df, usecols=[f"joint_temp_{j}"]) if isinstance(path_or_df, str) else path_or_df
    T = pd.to_numeric(df[f"joint_temp_{j}"], errors="coerce").to_numpy()
    T = T[np.isfinite(T) & (T >= 10.0)]
    return float(T.mean()) if T.size else float("nan")


MAX_BRACKET_MIN = 40.0   # 前後兩次六軸相隔超過這個（例如中間隔午餐）就不內插


def start_minutes(path):
    """資料夾名稱結尾的 YYYYMMDD_HHMMSS → 當天第幾分鐘。"""
    s = os.path.basename(os.path.dirname(path))[-6:]
    return int(s[:2]) * 60 + int(s[2:4]) + int(s[4:]) / 60.0


def mid_minutes(path, df=None):
    """一次量測的時間中點（當天第幾分鐘）：資料夾開始時間 + 用到的樣本 timestamp 平均 − 檔案第一筆 timestamp。"""
    import pandas as pd
    t_all = pd.read_csv(path, usecols=["timestamp"])["timestamp"].to_numpy()
    t_use = t_all if df is None else df["timestamp"].to_numpy()
    return start_minutes(path) + (float(np.mean(t_use)) - float(t_all[0])) / 60.0


def bracket(t, six_rows):
    """six_rows = [(t, 值…)]，回傳 (前, 後) 或 (前, None)（沒有夾住或相隔太久）。"""
    before = [r for r in six_rows if r[0] <= t]
    after = [r for r in six_rows if r[0] > t]
    b = before[-1] if before else None
    a = after[0] if after else None
    if b is not None and a is not None and a[0] - b[0] <= MAX_BRACKET_MIN:
        return b, a
    return b, None


def interp(t, b, a, k):
    """在 b、a 兩次六軸之間對時間線性內插第 k 個值；a 是 None 就用 b。"""
    if a is None:
        return b[k]
    w = (t - b[0]) / (a[0] - b[0])
    return b[k] + w * (a[k] - b[k])


def compare_pick_six(picks):
    """
    4. 取放 vs 六軸 FULL：每軸只用兩者都有的速度範圍各自回歸 B、Tc；
    每次取放用「前後兩次六軸」對時間線性內插到取放的時間中點再比（扣掉這段時間的溫度、時間漂移）。
    沒被夾住的（例如取放後接午餐）只和前一次六軸比，標「未夾」，不列入平均。
    """
    sixes = csvs("SIX", "six_constvel_six_p130_full_*")
    t_six = [mid_minutes(f) for f in sixes]
    t_pick = [mid_minutes(p, df) for _, _, df, p in picks]
    print(f"\n== 4. 取放 vs 六軸 FULL（六軸 {len(sixes)} 次、取放 FULL {len(picks)} 次；內插到同一時間）")
    print("   時間中點：" + "、".join(f"六軸 {hhmm(f)} → {int(t // 60)}:{t % 60:04.1f}" for f, t in zip(sixes, t_six)))
    print("   姿態不同、重力負載不同，Tc、B 不一定要相等；看差多少、跨次穩不穩定。")
    table = {}
    for j in range(6):
        segs = [s for _, r, _, _ in picks if "segments" in r[j] for s in r[j]["segments"]]
        vmin, vmax = min(abs(s["qd_mean"]) for s in segs), max(abs(s["qd_mean"]) for s in segs)
        lv = [v for v in six.SPEED_LEVELS if vmin - 1e-3 <= v <= vmax + 1e-3]
        lo, hi = min(lv) - 0.005, max(lv) + 0.005
        six_rows = []
        for f, t in zip(sixes, t_six):
            w = cf.analyze_constvel(f, center_deg=SIXQ, speeds=lv)[j]
            six_rows.append((t, w["B"], w["sd_B"], w["Tc"], w["sd_Tc"], mean_temp(f, j), hhmm(f)))
        print(f"\n   J{j}：速度 {', '.join(f'{v:g}' for v in lv)} rad/s")
        print("      " + "  ".join(f"六軸 {r[6]} B {r[1]:6.2f}±{r[2]:.2f} Tc {r[3]:.3f} T {r[5]:.1f}" for r in six_rows))
        rows = []
        for (tag, r, df, p), t in zip(picks, t_pick):
            a = fit_range(r[j].get("segments", []), lo, hi)
            if a is None:
                continue
            b6, a6 = bracket(t, six_rows)
            if b6 is None:
                continue
            ref = {k: interp(t, b6, a6, k) for k in (1, 3, 5)}
            ok = a6 is not None
            dB = 100 * (a["B"] / ref[1] - 1)
            dTc = 100 * (a["Tc"] / ref[3] - 1)
            rows.append(dict(tag=tag, t=t, B=a["B"], sd_B=a["sd_B"], Tc=a["Tc"], sd_Tc=a["sd_Tc"], T=mean_temp(df, j),
                             B6=ref[1], Tc6=ref[3], T6=ref[5], dB=dB, dTc=dTc, bracketed=ok,
                             by=f"{b6[6]}～{a6[6]}" if ok else f"{b6[6]}（未夾）"))
            print(f"      取放 {tag}  B {a['B']:6.2f}±{a['sd_B']:.2f}  Tc {a['Tc']:.3f}  T {mean_temp(df, j):.1f}   "
                  f"六軸內插（{rows[-1]['by']}）B {ref[1]:6.2f}  Tc {ref[3]:.3f}  T {ref[5]:.1f}   "
                  f"差 B {dB:+5.1f}%  Tc {dTc:+5.1f}%")
        good = [x for x in rows if x["bracketed"]]
        if good:
            print(f"      有夾住的 {len(good)} 次平均：B {np.mean([x['dB'] for x in good]):+.1f}%"
                  f"（{min(x['dB'] for x in good):+.1f}～{max(x['dB'] for x in good):+.1f}）  "
                  f"Tc {np.mean([x['dTc'] for x in good]):+.1f}%"
                  f"（{min(x['dTc'] for x in good):+.1f}～{max(x['dTc'] for x in good):+.1f}）")
        table[j] = dict(six=six_rows, pick=rows)
    plot_pick_six(table)
    return table


def run_order(table):
    """
    所有量測（六軸、取放）依時間排成等間距的位置：x = 第幾次量測，不是實際時間（午餐那種長間隔不會拉開）。
    回傳 [(t_min, 種類, "HH:MM")…]，種類是 "six" 或 "pick"。
    """
    runs = {(r[0], "six", r[6]) for r in table[0]["six"]}
    runs |= {(x["t"], "pick", x["tag"]) for j in table for x in table[j]["pick"]}
    return [(t, kind, f"{tag[:2]}:{tag[2:]}") for t, kind, tag in sorted(runs)]


def plot_pick_six(table):
    """
    六軸 × (Tc, B)：x 軸是量測順序（等間距、刻度寫開始時間），六軸定速一條線、取放點；
    中間間隔超過 MAX_BRACKET_MIN（午餐）的地方畫虛線、不連線。圖存在 data_1210/analysis/ 下的時間戳資料夾。
    """
    from datetime import datetime
    sys.path.insert(0, os.path.join(ROOT, "analysis", "health"))
    import health_index as hx
    plt = hx._setup_mpl()
    c_six, c_pick = hx.COL["series"], "#e8711a"
    order = run_order(table)
    pos = {(kind, round(t, 6)): i for i, (t, kind, _) in enumerate(order)}
    xs = lambda kind, ts: np.array([pos[(kind, round(t, 6))] for t in ts])
    t_all = np.array([o[0] for o in order])
    gaps = np.flatnonzero(np.diff(t_all) > MAX_BRACKET_MIN)            # 午餐：在兩個位置中間畫分隔線
    fig, axes = plt.subplots(6, 2, figsize=(13, 17), sharex=True)
    for j in range(6):
        s = table[j]["six"]
        p = table[j]["pick"]
        for col, (k, sd, name) in enumerate(((3, 4, "Tc [Nm]"), (1, 2, "B [Nm·s/rad]"))):
            ax = axes[j, col]
            t6 = np.array([r[0] for r in s])
            x6 = xs("six", t6)
            y6 = np.array([r[k] for r in s]); e6 = np.array([r[sd] for r in s])
            cut = np.flatnonzero(np.diff(t6) > MAX_BRACKET_MIN) + 1         # 午餐這種長間隔不連線（也不內插）
            for n, idx in enumerate(np.split(np.arange(len(t6)), cut)):
                ax.errorbar(x6[idx], y6[idx], yerr=e6[idx], color=c_six, marker="o", ms=6, lw=2, capsize=3,
                            label="六軸定速（SIX）" if n == 0 else None)
            key, ksd = ("Tc", "sd_Tc") if k == 3 else ("B", "sd_B")
            xp = xs("pick", [x["t"] for x in p])
            ax.errorbar(xp, [x[key] for x in p], yerr=[x[ksd] for x in p], color=c_pick, marker="s", ms=7, lw=0,
                        elinewidth=1.5, capsize=3, label="取放（搬運段）")
            for g in gaps:
                ax.axvline(g + 0.5, color=hx.COL["grid"], lw=1.5, ls="--")
            ax.set_ylabel(f"J{j} {name}")
            ax.grid(True, axis="y", color=hx.COL["grid"], lw=0.8)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
    axes[0, 0].set_title("Tc"); axes[0, 1].set_title("B")
    axes[0, 1].legend(loc="best", frameon=False)
    for g in gaps:
        for ax in axes[0]:
            ax.text(g + 0.5, 1.0, "午休", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                    color=hx.COL.get("text2", "#666666"), fontsize=10)
    labels = [f"{hm}\n{'六軸' if kind == 'six' else '取放'}" for _, kind, hm in order]
    for ax in axes[-1]:
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(labels)
        ax.set_xlim(-0.5, len(order) - 0.5)
        ax.set_xlabel("量測（依時間順序，刻度為開始時間）")
    fig.suptitle("12/10 取放 vs 六軸定速（同一速度範圍）", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    out = os.path.join(D, "analysis", f"pick_vs_six_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out, exist_ok=True)
    fig.savefig(os.path.join(out, "pick_vs_six_1210.png"), dpi=130)
    print(f"\n   圖：{os.path.join(out, 'pick_vs_six_1210.png')}")


if __name__ == "__main__":
    picks_all = csvs("PICK", "pick_place_p130_*")
    print("== 1. 動作檢查（剪掉開頭移到 A 上方那段）")
    for p in picks_all:
        st = STAGE_OF(p)
        moves, poses = pp.plan_pick_place(pp.stage_speeds(st))
        df, k0 = trim_approach(ppf.load_csv(p), poses)
        ok, lines = ppf.run_check(df, moves, poses, W)
        print(f"-- {st} {hhmm(p)}（剪掉前 {k0} 筆）：{'全部 OK' if ok else '有 FAIL'}")
        print("\n".join("   " + l for l in lines))

    print("\n== 2. 上機的 program.script 和目前程式是否相同")
    for p in picks_all:
        st = STAGE_OF(p)
        moves, poses = pp.plan_pick_place(pp.stage_speeds(st))
        mine = pp.build_urscript(moves, poses).strip()
        theirs = open(os.path.join(os.path.dirname(p), "program.script"), encoding="utf-8").read().strip()
        print(f"   {st} {hhmm(p)}：{'相同' if mine == theirs else '不同'}")

    print("\n== 3. 取放 FULL 搬運段（剪掉開頭後）")
    fulls = [p for p in picks_all if STAGE_OF(p) == "FULL"]
    moves, poses = pp.plan_pick_place(pp.stage_speeds("FULL"))
    picks = []
    for p in fulls:
        df, _ = trim_approach(ppf.load_csv(p), poses)
        r = ppf.analyze_transfer(df, W)
        picks.append((hhmm(p), r, df, p))
        print(f"-- 取放 FULL {hhmm(p)}")
        print("   軸       B      ±      Tc      ±      H̄    段數    速度範圍 [rad/s]   T [°C]")
        for j in range(6):
            a = r[j]
            if "skip" in a:
                print(f"   J{j}  {a['skip']}"); continue
            print(f"   J{j} {a['B']:7.3f} {a['sd_B']:6.3f} {a['Tc']:7.3f} {a['sd_Tc']:6.3f} {a['H']:+8.3f}  "
                  f"{a['n_pos']}/{a['n_neg']}   {a['v_range'][0]:.3f}～{a['v_range'][1]:.3f}   {mean_temp(df, j):5.1f}")

    compare_pick_six(picks)
