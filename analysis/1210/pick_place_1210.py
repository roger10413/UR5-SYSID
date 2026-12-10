"""12/10 新取放（機台上下料，六軸都動）第一次上機：動作檢查、取放的摩擦、和同一天的六軸定速 FULL 比較。

資料：F:\\cluade_code\\ur5\\data_1210\\{PICK,SIX,WARMUP}（雲端 UR5_Data/PICK、SIX、WARMUP）
1. run_check（動作檢查）：開頭「從目前位置移到 A 上方」那段 movej 先剪掉再檢查 ——
   從 SIX 出發時，那段會整段掃過 J2、J3 的窗口，被當成多一次搬運（12/10 QUICK 的 J2、J3 FAIL 就是這個）。
2. 上機的 program.script 和目前程式產生的是否相同。
3. 取放 FULL 的搬運段摩擦（剪掉開頭那段後重算）。
4. 取放 vs 六軸 FULL：每軸只用兩者都有的速度範圍，各自回歸 B、Tc（六軸用 analyze_constvel 指定速度檔，
   取放用同一個範圍內的定速段），並列出時間與該軸平均溫度。姿態不同（取放是兩站之間、六軸是 SIX），
   重力負載不同，Tc、B 不一定要相等；這裡先看差多少、跨次是否穩定。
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


trim_approach = pp.trim_approach   # 剪掉開頭移到 A 上方那段（12/10 起程式本身也這樣做）


def fit_range(segs, lo, hi):
    """取放定速段：只留 lo ≤ |qd| ≤ hi，正反方向各自回歸再合併（同 analyze_transfer）。"""
    sp = [s for s in segs if s["d"] > 0 and lo <= abs(s["qd_mean"]) <= hi]
    sn = [s for s in segs if s["d"] < 0 and lo <= abs(s["qd_mean"]) <= hi]
    if len(sp) < 3 or len(sn) < 3:
        return None
    bp, cp, sbp, scp, _ = pp._fit_direction(sp, +1)
    bn, cn, sbn, scn, _ = pp._fit_direction(sn, -1)
    return dict(B=0.5 * (bp + bn), sd_B=0.5 * np.hypot(sbp, sbn), Tc=0.5 * (cp + cn), sd_Tc=0.5 * np.hypot(scp, scn),
                n=(len(sp), len(sn)))


def mean_temp(path_or_df, j):
    import pandas as pd
    df = pd.read_csv(path_or_df, usecols=[f"joint_temp_{j}"]) if isinstance(path_or_df, str) else path_or_df
    T = pd.to_numeric(df[f"joint_temp_{j}"], errors="coerce").to_numpy()
    T = T[np.isfinite(T) & (T >= 10.0)]
    return float(T.mean()) if T.size else float("nan")


if __name__ == "__main__":
    picks_all = csvs("PICK", "pick_place_p130_*")
    print("== 1. 動作檢查（剪掉開頭移到 A 上方那段）")
    for p in picks_all:
        st = STAGE_OF(p)
        moves, poses = pp.plan_pick_place(pp.stage_speeds(st))
        df, k0 = trim_approach(pp.load_csv(p), poses)
        ok, lines = pp.run_check(df, moves, poses, W)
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
        df, _ = trim_approach(pp.load_csv(p), poses)
        r = pp.analyze_transfer(df, W)
        picks.append((hhmm(p), r, df))
        print(f"-- 取放 FULL {hhmm(p)}")
        print("   軸       B      ±      Tc      ±      H̄    段數    速度範圍 [rad/s]   T [°C]")
        for j in range(6):
            a = r[j]
            if "skip" in a:
                print(f"   J{j}  {a['skip']}"); continue
            print(f"   J{j} {a['B']:7.3f} {a['sd_B']:6.3f} {a['Tc']:7.3f} {a['sd_Tc']:6.3f} {a['H']:+8.3f}  "
                  f"{a['n_pos']}/{a['n_neg']}   {a['v_range'][0]:.3f}～{a['v_range'][1]:.3f}   {mean_temp(df, j):5.1f}")

    sixes = csvs("SIX", "six_constvel_six_p130_full_*")
    print(f"\n== 4. 取放 vs 六軸 FULL（只用兩者都有的速度；六軸 {len(sixes)} 次、取放 FULL {len(picks)} 次）")
    print("   姿態不同、重力負載不同：先看差多少，跨次穩不穩定。")
    for j in range(6):
        segs = [s for _, r, _ in picks if "segments" in r[j] for s in r[j]["segments"]]
        if not segs:
            print(f"   J{j}：取放沒有定速段"); continue
        vmin, vmax = min(abs(s["qd_mean"]) for s in segs), max(abs(s["qd_mean"]) for s in segs)
        lv = [v for v in six.SPEED_LEVELS if vmin - 1e-3 <= v <= vmax + 1e-3]
        lo, hi = min(lv) - 0.005, max(lv) + 0.005
        print(f"\n   J{j}：六軸速度檔 {', '.join(f'{v:g}' for v in lv)}；取放取 {lo:.3f}～{hi:.3f} rad/s 的定速段")
        rows = []
        for f in sixes:
            w = six.analyze_constvel(f, center_deg=SIXQ, speeds=lv)[j]
            rows.append((f"六軸 {hhmm(f)}", w["B"], w["sd_B"], w["Tc"], w["sd_Tc"], mean_temp(f, j)))
        for t, r, df in picks:
            a = fit_range(r[j].get("segments", []), lo, hi)
            if a:
                rows.append((f"取放 {t}", a["B"], a["sd_B"], a["Tc"], a["sd_Tc"], mean_temp(df, j)))
        for tag, b, sb, tc, stc, T in rows:
            print(f"      {tag}   B {b:7.3f} ± {sb:5.3f}   Tc {tc:6.3f} ± {stc:5.3f}   T {T:5.1f}")
        s_rows = [r for r in rows if r[0].startswith("六軸")]
        p_rows = [r for r in rows if r[0].startswith("取放")]
        if s_rows and p_rows:
            dB = 100 * (np.mean([r[1] for r in p_rows]) / np.mean([r[1] for r in s_rows]) - 1)
            dT = 100 * (np.mean([r[3] for r in p_rows]) / np.mean([r[3] for r in s_rows]) - 1)
            print(f"      取放 / 六軸 − 1：B {dB:+.1f}%   Tc {dT:+.1f}%")
