"""12/10 新取放（機台上下料，六軸都動）第一次上機：動作檢查、取放的摩擦、和同一天的六軸定速 FULL 比較。

資料：F:\\cluade_code\\ur5\\data_1210\\{PICK,SIX,WARMUP}（雲端 UR5_Data/PICK、SIX、WARMUP）
1. run_check（動作檢查）：開頭「從目前位置移到 A 上方」那段 movej 先剪掉再檢查 ——
   從 SIX 出發時，那段會整段掃過 J2、J3 的窗口，被當成多一次搬運（12/10 QUICK 的 J2、J3 FAIL 就是這個）。
2. 上機的 program.script 和目前程式產生的是否相同。
3. 取放 FULL 的搬運段摩擦（剪掉開頭那段後重算；pick_place_fit.summary_lines：Tc、各速度的 τ_f，B 只列 J0）。
4. 取放 vs 六軸 FULL（12/14 改：B 換成同一個速度的摩擦力矩 τ_f）：
   - Tc：每軸只用兩者都有的速度範圍，各自回歸（六軸用 analyze_constvel 指定速度檔，取放用同一個範圍內的定速段）。
   - τ_f：同一個速度直接比，不經過回歸。取放每個速度檔的 τ_f（friction_levels）和六軸九檔摩擦曲線
     （health_index 的段落與配對）在同一個目標速度的值比；六軸範圍外（J0 的 0.25、0.30）不比。
     曲線在 log 速度上內插：J0 的取放速度剛好在六軸節點上；J1～J5 多在節點之間，log 和線性內插差 0.2～0.6%
     （0.03～0.12 rad/s；留一檢查 J0～J2 線性較準、J3～J5 不一定），當成這個比較的方法不確定度。
     τ̄_f = 取放可比的那幾個速度的平均；誤差棒由每檔兩對的差合成（每檔自由度 1），只是參考。
   - B 只比 J0：其他軸跟著 J0 動，速度較低（J1、J3、J4 約 0.01～0.10，J2 0.012～0.12，J5 0.018～0.18 rad/s），
     B·Δv 在總力矩中佔比小，斜率 B 會把力矩的小差異放大 3～8 倍。
   每次取放用前後兩次六軸對時間線性內插到取放的時間中點再比；沒被夾住的（取放 #1 後面接午餐）只和前一次六軸比，
   不列入平均。姿態不同（取放是兩站之間、六軸是 SIX），重力負載不同，不一定要相等；這裡看差多少、跨次是否穩定。
   圖存在 data_1210/analysis/：pick_vs_six_1210.png（左 Tc、右 τ̄_f）、pick_vs_six_tauf_diff.png（每個速度的差 %）。
"""
import glob
import os
import sys
from datetime import datetime

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "robot"))
import ur5_pick_place_ident as pp  # noqa: E402
import ur5_six_axis_ident as six  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # 分析函式（analysis/lib）
import constvel_fit as cf  # noqa: E402
import pick_place_fit as ppf  # noqa: E402
sys.path.insert(0, os.path.join(ROOT, "analysis", "health"))
import health_index as hx  # noqa: E402  六軸的摩擦曲線（同健康指標）

D = r"F:\cluade_code\ur5\data_1210"
SIXQ = six.POSES["SIX"]["q_deg"]
W = pp.transfer_windows()          # 12/10 用的就是目前的預設站點（第 2 段會確認 program.script 相同）
STAGE_OF = lambda p: "QUICK" if "_quick_" in p else ("MID" if "_mid_" in p else "FULL")
hhmm = lambda p: os.path.basename(os.path.dirname(p))[-6:-2]
CURVE = np.array(hx.CURVE_SPEEDS)  # 六軸九檔 0.005～0.20 rad/s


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
    """six_rows = [dict(t=…)…]（依時間），回傳 (前, 後) 或 (前, None)（沒有夾住或相隔太久）。"""
    before = [r for r in six_rows if r["t"] <= t]
    after = [r for r in six_rows if r["t"] > t]
    b = before[-1] if before else None
    a = after[0] if after else None
    if b is not None and a is not None and a["t"] - b["t"] <= MAX_BRACKET_MIN:
        return b, a
    return b, None


def interp(t, b, a, key):
    """在 b、a 兩次六軸之間對時間線性內插（數字或陣列）；a 是 None 就用 b。"""
    if a is None:
        return b[key]
    w = (t - b["t"]) / (a["t"] - b["t"])
    return b[key] + w * (a[key] - b[key])


def six_curve(path):
    """六軸定速一次：每軸九個速度檔的 τ_f 與標準誤（health_index 的段落與配對，同健康指標的摩擦曲線）。"""
    arr = hx.load_arrays(path)
    win = cf.window_bounds(SIXQ)
    out = {}
    for j in range(6):
        lo, hi = win[j]
        segs = hx.plateau_segments(arr, j, hx.CURVE_SPEEDS, lo, hi, cf.K_AXIS[j])
        pf = [hx.pair_friction(segs, v) for v in hx.CURVE_SPEEDS]
        out[j] = (np.array([p[0] for p in pf]), np.array([p[1] for p in pf]))
    return out


def on_curve(speed, curve):
    """六軸摩擦曲線在 speed 的值（log 速度線性內插）；超出 0.005～0.20 回傳 NaN（不外插）。"""
    if not (CURVE[0] - 1e-9 <= speed <= CURVE[-1] + 1e-9):
        return float("nan")
    return float(np.interp(np.log(speed), np.log(CURVE), curve))


def common_levels(picks, j):
    """各次取放第 j 軸都有、而且目標速度在六軸範圍內的速度檔：{目標速度: 各次實際速度平均}（依速度排序）。"""
    per = []
    for _, r, _, _ in picks:
        lv = r[j].get("levels") or []
        per.append({round(x["v"], 6): x["speed"] for x in lv if CURVE[0] - 1e-9 <= x["v"] <= CURVE[-1] + 1e-9})
    keys = set.intersection(*(set(p) for p in per)) if per else set()
    return {v: float(np.mean([p[v] for p in per])) for v in sorted(keys)}


def compare_pick_six(picks):
    """
    4. 取放 vs 六軸 FULL：Tc 用兩者都有的速度範圍各自回歸；τ_f 同一個速度直接比；B 只比 J0。
    每次取放用「前後兩次六軸」對時間線性內插到取放的時間中點再比（扣掉這段時間的溫度、時間漂移）。
    沒被夾住的（例如取放後接午餐）只和前一次六軸比，標「未夾」，不列入平均。
    """
    sixes = csvs("SIX", "six_constvel_six_p130_full_*")
    t_six = [mid_minutes(f) for f in sixes]
    curves = [six_curve(f) for f in sixes]
    t_pick = [mid_minutes(p, df) for _, _, df, p in picks]
    print(f"\n== 4. 取放 vs 六軸 FULL（六軸 {len(sixes)} 次、取放 FULL {len(picks)} 次；內插到同一時間）")
    print("   時間中點：" + "、".join(f"六軸 {hhmm(f)} → {int(t // 60)}:{t % 60:04.1f}" for f, t in zip(sixes, t_six)))
    print("   姿態不同、重力負載不同，不一定要相等；看差多少、跨次穩不穩定。")
    table = {}
    for j in range(6):
        segs = [s for _, r, _, _ in picks if "segments" in r[j] for s in r[j]["segments"]]
        vmin, vmax = min(abs(s["qd_mean"]) for s in segs), max(abs(s["qd_mean"]) for s in segs)
        lv = [v for v in six.SPEED_LEVELS if vmin - 1e-3 <= v <= vmax + 1e-3]
        lo, hi = min(lv) - 0.005, max(lv) + 0.005
        levels = common_levels(picks, j)                 # τ_f 可比的速度檔
        six_rows = []
        for f, t, c in zip(sixes, t_six, curves):
            w = cf.analyze_constvel(f, center_deg=SIXQ, speeds=lv)[j]
            tf = np.array([on_curve(v, c[j][0]) for v in levels])
            se = np.array([on_curve(v, c[j][1]) for v in levels])
            six_rows.append(dict(t=t, B=w["B"], sd_B=w["sd_B"], Tc=w["Tc"], sd_Tc=w["sd_Tc"], T=mean_temp(f, j), tag=hhmm(f),
                                 curve=c[j][0], tauf=float(np.mean(tf)), se_tauf=float(np.sqrt(np.sum(se ** 2)) / len(se))))
        print(f"\n   J{j}：Tc{'、B' if j in ppf.B_JOINTS else ''} 用速度 {', '.join(f'{v:g}' for v in lv)} rad/s；"
              f"τ_f 比 {len(levels)} 個速度（目標 {', '.join(f'{v:.3f}' for v in levels)}）")
        print("      " + "  ".join(f"六軸 {r['tag']} Tc {r['Tc']:.3f} τ̄_f {r['tauf']:.3f}"
                                  + (f" B {r['B']:6.2f}" if j in ppf.B_JOINTS else "") + f" T {r['T']:.1f}" for r in six_rows))
        rows = []
        for (tag, r, df, p), t in zip(picks, t_pick):
            a = fit_range(r[j].get("segments", []), lo, hi)
            b6, a6 = bracket(t, six_rows)
            if a is None or b6 is None:
                continue
            ok = a6 is not None
            c6 = interp(t, b6, a6, "curve")
            mine = {round(x["v"], 6): x for x in (r[j].get("levels") or [])}
            pts = [(v, mine[v]["tauf"], mine[v]["se"], on_curve(v, c6)) for v in levels]
            d_lv = np.array([100 * (tf / ref - 1) for _, tf, _, ref in pts])
            tf_p = float(np.mean([x[1] for x in pts]))
            tf_6 = float(np.mean([x[3] for x in pts]))
            se_p = np.array([x[2] for x in pts])
            se_p = float(np.sqrt(np.sum(se_p ** 2)) / len(se_p)) if np.all(np.isfinite(se_p)) else float("nan")
            row = dict(tag=tag, t=t, Tc=a["Tc"], sd_Tc=a["sd_Tc"], B=a["B"], sd_B=a["sd_B"], T=mean_temp(df, j),
                       Tc6=interp(t, b6, a6, "Tc"), B6=interp(t, b6, a6, "B"), T6=interp(t, b6, a6, "T"),
                       tauf=tf_p, se_tauf=se_p, tauf6=tf_6, pts=pts, d_lv=d_lv, bracketed=ok,
                       by=f"{b6['tag']}～{a6['tag']}" if ok else f"{b6['tag']}（未夾）")
            row.update(dTc=100 * (row["Tc"] / row["Tc6"] - 1), dB=100 * (row["B"] / row["B6"] - 1),
                       dTauf=100 * (tf_p / tf_6 - 1))
            rows.append(row)
            print(f"      取放 {tag}  Tc {row['Tc']:.3f}  τ̄_f {tf_p:.3f}" + (f"  B {row['B']:6.2f}" if j in ppf.B_JOINTS else "")
                  + f"  T {row['T']:.1f}   六軸內插（{row['by']}）Tc {row['Tc6']:.3f}  τ̄_f {tf_6:.3f}"
                  + (f"  B {row['B6']:6.2f}" if j in ppf.B_JOINTS else "") + f"  T {row['T6']:.1f}")
            print(f"         差 Tc {row['dTc']:+5.1f}%  τ̄_f {row['dTauf']:+5.1f}%" + (f"  B {row['dB']:+5.1f}%" if j in ppf.B_JOINTS else "")
                  + "   每個速度 τ_f 差 " + " ".join(f"{x:+.1f}" for x in d_lv) + " %")
        good = [x for x in rows if x["bracketed"]]
        if good:
            allv = np.concatenate([x["d_lv"] for x in good])
            print(f"      有夾住的 {len(good)} 次：Tc 差 {np.mean([x['dTc'] for x in good]):+.1f}%"
                  f"（{min(x['dTc'] for x in good):+.1f}～{max(x['dTc'] for x in good):+.1f}）；"
                  f"每個速度 τ_f 差 {allv.min():+.1f}～{allv.max():+.1f}%，平均絕對值 {np.mean(np.abs(allv)):.1f}%"
                  + (f"；B 差 {np.mean([x['dB'] for x in good]):+.1f}%" if j in ppf.B_JOINTS else ""))
        table[j] = dict(six=six_rows, pick=rows)
    out = os.path.join(D, "analysis", f"pick_vs_six_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out, exist_ok=True)
    plot_pick_six(table, out)
    plot_tauf_diff(table, out)
    return table


def run_order(table):
    """
    所有量測（六軸、取放）依時間排成等間距的位置：x = 第幾次量測，不是實際時間（午餐那種長間隔不會拉開）。
    回傳 [(t_min, 種類, "HH:MM")…]，種類是 "six" 或 "pick"。
    """
    runs = {(r["t"], "six", r["tag"]) for r in table[0]["six"]}
    runs |= {(x["t"], "pick", x["tag"]) for j in table for x in table[j]["pick"]}
    return [(t, kind, f"{tag[:2]}:{tag[2:]}") for t, kind, tag in sorted(runs)]


def _axes_style(ax):
    ax.grid(True, axis="y", color=hx.COL["grid"], lw=0.8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def plot_pick_six(table, out):
    """
    六軸 × (Tc, τ̄_f)：x 軸是量測順序（等間距、刻度寫開始時間），六軸定速一條線、取放點；
    中間間隔超過 MAX_BRACKET_MIN（午餐）的地方畫虛線、不連線。
    """
    plt = hx._setup_mpl()
    c_six, c_pick = hx.COL["series"], "#e8711a"
    order = run_order(table)
    pos = {(kind, round(t, 6)): i for i, (t, kind, _) in enumerate(order)}
    xs = lambda kind, ts: np.array([pos[(kind, round(t, 6))] for t in ts])
    t_all = np.array([o[0] for o in order])
    gaps = np.flatnonzero(np.diff(t_all) > MAX_BRACKET_MIN)            # 午餐：在兩個位置中間畫分隔線
    fig, axes = plt.subplots(6, 2, figsize=(13, 17), sharex=True)
    for j in range(6):
        s, p = table[j]["six"], table[j]["pick"]
        # τ 用 mathtext 畫：中文字型（Microsoft JhengHei）沒有希臘字母 τ，直接寫會變成方框
        for col, (key, ksd, name) in enumerate((("Tc", "sd_Tc", "Tc [N·m]"), ("tauf", "se_tauf", r"$\bar{\tau}_f$ [N·m]"))):
            ax = axes[j, col]
            t6 = np.array([r["t"] for r in s])
            x6 = xs("six", t6)
            y6, e6 = np.array([r[key] for r in s]), np.nan_to_num([r[ksd] for r in s])
            cut = np.flatnonzero(np.diff(t6) > MAX_BRACKET_MIN) + 1         # 午餐這種長間隔不連線（也不內插）
            for n, idx in enumerate(np.split(np.arange(len(t6)), cut)):
                ax.errorbar(x6[idx], y6[idx], yerr=e6[idx], color=c_six, marker="o", ms=6, lw=2, capsize=3,
                            label="六軸定速（SIX）" if n == 0 else None)
            xp = xs("pick", [x["t"] for x in p])
            ax.errorbar(xp, [x[key] for x in p], yerr=np.nan_to_num([x[ksd] for x in p]), color=c_pick, marker="s", ms=7,
                        lw=0, elinewidth=1.5, capsize=3, label="取放（搬運段）")
            for g in gaps:
                ax.axvline(g + 0.5, color=hx.COL["grid"], lw=1.5, ls="--")
            ax.set_ylabel(f"J{j} {name}")
            _axes_style(ax)
    axes[0, 0].set_title("Tc")
    axes[0, 1].set_title(r"$\bar{\tau}_f$（取放可比的速度上，摩擦力矩的平均）")
    axes[0, 1].legend(loc="best", frameon=False)
    for g in gaps:
        for ax in axes[0]:
            # 標在圖框內、壓在虛線上（白底）：放在圖框上緣會和右欄較長的標題重疊
            ax.text(g + 0.5, 0.98, "午休", transform=ax.get_xaxis_transform(), ha="center", va="top",
                    color=hx.COL["ink2"], fontsize=10, bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    labels = [f"{hm}\n{'六軸' if kind == 'six' else '取放'}" for _, kind, hm in order]
    for ax in axes[-1]:
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(labels)
        ax.set_xlim(-0.5, len(order) - 0.5)
        ax.set_xlabel("量測（依時間順序，刻度為開始時間）")
    fig.suptitle("12/10 取放 vs 六軸定速（同一速度範圍）", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(os.path.join(out, "pick_vs_six_1210.png"), dpi=130)
    plt.close(fig)
    print(f"\n   圖：{os.path.join(out, 'pick_vs_six_1210.png')}")


def plot_tauf_diff(table, out):
    """每軸一格：x = 速度（對數），y = 取放比六軸高多少 %（同一個速度）。前後六軸內插的實線，沒被夾住的空心灰點；灰帶 ±2%。"""
    from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator
    plt = hx._setup_mpl()
    c_pick, c_gray = "#e8711a", "#9a9a9a"
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5), sharex=True)
    lim = 6.0
    for j in range(6):
        ax = axes.flat[j]
        good = [x for x in table[j]["pick"] if x["bracketed"]]
        for x in table[j]["pick"]:
            spd = [pt[0] for pt in x["pts"]]
            hm = f"{x['tag'][:2]}:{x['tag'][2:]}"
            if not x["bracketed"]:
                ax.plot(spd, x["d_lv"], ls="none", marker="s", ms=7, mfc="white", mec=c_gray, mew=1.5,
                        label=f"取放 {hm}（午休前、沒被夾住）")
            else:
                k = good.index(x)
                ax.plot(spd, x["d_lv"], color=c_pick, lw=2, marker="s", ms=7, alpha=1.0 if k == 0 else 0.55,
                        label=f"取放 {hm}（前後六軸內插）")
            if len(x["d_lv"]):
                lim = max(lim, float(np.ceil(np.nanmax(np.abs(x["d_lv"])))) + 1.0)
        ax.axhline(0, color=hx.COL["ink2"], lw=1)
        ax.axhspan(-2, 2, color=hx.COL["band"], zorder=0)
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(FixedLocator([0.01, 0.02, 0.05, 0.1, 0.2]))
        ax.xaxis.set_major_formatter(FixedFormatter(["0.01", "0.02", "0.05", "0.1", "0.2"]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_title(f"J{j}", loc="left")
        _axes_style(ax)
        if j % 3 == 0:
            ax.set_ylabel("取放比六軸高 [%]")
        if j >= 3:
            ax.set_xlabel("速度 [rad/s]（對數）")
    for ax in axes.flat:
        ax.set_ylim(-lim, lim)
    axes.flat[0].legend(loc="lower right", frameon=False, fontsize=10)
    fig.suptitle("同一個速度的摩擦力矩：取放 vs 六軸定速（灰帶 ±2%）")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "pick_vs_six_tauf_diff.png"), dpi=150)
    plt.close(fig)
    print(f"   圖：{os.path.join(out, 'pick_vs_six_tauf_diff.png')}")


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
        print(f"-- 取放 FULL {hhmm(p)}（溫度 " + "、".join(f"J{j} {mean_temp(df, j):.1f}" for j in range(6)) + " °C）")
        print("\n".join("   " + l for l in ppf.summary_lines(r, {}, W)))

    compare_pick_six(picks)
