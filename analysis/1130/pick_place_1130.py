"""11/30 取放情境第一次上機：動作檢查、取放 FULL 的摩擦、和暖機批（六軸定速，同一天）在同一段速度範圍比較。

資料：F:\\cluade_code\\ur5\\data_1130\\{PICK,WARMUP}（雲端 UR5_Data/PICK、UR5_Data/WARMUP）
1. run_check：定速段數、target_qd 是否等於規劃、A/B 停留姿態是否等於程式 IK、下降上升是否垂直（上機那版程式還沒有這段，離線補做）。
2. 上機的 program.script 和目前程式產生的是否相同（確認上機用的是預設兩站、同一組速度）。
3. 暖機 6 批（QUICK 1 批 + FULL 5 批）的 B 隨時間。
4. 取放 FULL 搬運段 vs 暖機最後一批：每軸取兩者重疊的速度範圍，各自重新回歸 B、Tc。
"""
import os, sys, json, glob
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "robot"))
import ur5_pick_place_ident as pp  # noqa: E402
import ur5_six_axis_ident as six  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # 分析函式（analysis/lib）
import constvel_fit as cf  # noqa: E402
import pick_place_fit as ppf  # noqa: E402

D = r"F:\cluade_code\ur5\data_1130"
PQ = glob.glob(os.path.join(D, "PICK", "pick_place_p130_quick_*", "*.csv"))[0]
PF = glob.glob(os.path.join(D, "PICK", "pick_place_p130_full_*", "*.csv"))[0]
WQ = sorted(glob.glob(os.path.join(D, "WARMUP", "six_warmup_quick_*", "block_*.csv")))
WF = sorted(glob.glob(os.path.join(D, "WARMUP", "six_warmup_full_*", "block_*.csv")))
SIXQ = six.POSES["SIX"]["q_deg"]
# 11/30 上機用的站點（robot/ur5_pick_place_ident.py 12/10 起改成機台上下料的新站點，分析 11/30 資料要固定用這組）
STATIONS_1130 = {"A": (160.0, -84.63, 58.94, -64.31, -90.0, -15.0),
                 "B": (200.0, -103.62, 76.29, -62.67, -90.0, 15.0)}
W = pp.transfer_windows(stations=STATIONS_1130)


def fit_range(segs, lo, hi):
    """取放定速段：只留 lo ≤ |qd| ≤ hi，正反方向各自回歸再合併（同 analyze_transfer）。"""
    sp = [s for s in segs if s["d"] > 0 and lo <= abs(s["qd_mean"]) <= hi]
    sn = [s for s in segs if s["d"] < 0 and lo <= abs(s["qd_mean"]) <= hi]
    if len(sp) < 3 or len(sn) < 3:
        return None
    bp, cp, sbp, _, _ = ppf._fit_direction(sp, +1)
    bn, cn, sbn, _, _ = ppf._fit_direction(sn, -1)
    return dict(B=0.5 * (bp + bn), sd_B=0.5 * np.hypot(sbp, sbn), Tc=0.5 * (cp + cn), n=(len(sp), len(sn)))


if __name__ == "__main__":
    print("== 1. 動作檢查")
    for name, path, stage in (("QUICK", PQ, "QUICK"), ("FULL", PF, "FULL")):
        moves, poses = pp.plan_pick_place(pp.stage_speeds(stage), stations=STATIONS_1130)
        ok, lines = ppf.run_check(path, moves, poses, W)
        print(f"-- {name}：{'全部 OK' if ok else '有 FAIL'}")
        print("\n".join("   " + l for l in lines))

    print("\n== 2. 上機的 program.script 和目前程式是否相同")
    for name, path, stage in (("QUICK", PQ, "QUICK"), ("FULL", PF, "FULL")):
        moves, poses = pp.plan_pick_place(pp.stage_speeds(stage), stations=STATIONS_1130)
        mine = pp.build_urscript(moves, poses).strip()
        theirs = open(os.path.join(os.path.dirname(path), "program.script"), encoding="utf-8").read().strip()
        print(f"   {name}：{'相同' if mine == theirs else '不同'}")

    print("\n== 3. 暖機每批 B（0.05～0.20 rad/s）")
    hist = []
    for f in (glob.glob(os.path.join(D, "WARMUP", "six_warmup_quick_*", "warmup_history.json"))
              + glob.glob(os.path.join(D, "WARMUP", "six_warmup_full_*", "warmup_history.json"))):
        hist.append(json.load(open(f, encoding="utf-8")))
    print("   批          " + "".join(f"{'B' + str(j):>8}" for j in range(6)) + "   T0～T5 平均")
    for h, tag in zip(hist, ("QUICK", "FULL")):
        for r in h["history"]:
            print(f"   {tag} {r['block']}   " + "".join(f"{b:8.3f}" for b in r["B"])
                  + "   " + " ".join(f"{t:.1f}" for t in r["T"]))
        if tag == "FULL":
            print(f"   結果：{h['result']}")

    # 依時間排列的所有六軸定速類資料（暖機批、六軸 FULL）與取放 FULL
    PFS = sorted(glob.glob(os.path.join(D, "PICK", "pick_place_p130_full_*", "*.csv")))
    SIXF = sorted(glob.glob(os.path.join(D, "SIX", "six_constvel_six_p130_full_*", "six_constvel_*.csv")))
    hhmm = lambda p: os.path.basename(os.path.dirname(p))[-6:-2]
    picks = [(hhmm(p), ppf.analyze_transfer(p, W)) for p in PFS]

    def pick_levels(j, base):
        segs = picks[0][1][j]["segments"]
        vmin, vmax = min(abs(s["qd_mean"]) for s in segs), max(abs(s["qd_mean"]) for s in segs)
        return [v for v in base if vmin - 1e-3 <= v <= vmax + 1e-3]

    for title, base, sixes in (
            ("4. 時間序列：0.05 以上、取放也有的速度（暖機批只有 0.05～0.20）",
             [0.05, 0.08, 0.12, 0.16, 0.20], [(f"暖機{k + 1}", f) for k, f in enumerate(WF)] + [("六軸", f) for f in SIXF]),
            ("5. 六軸 FULL vs 取放：取放有的全部六軸速度檔", list(six.SPEED_LEVELS), [("六軸", f) for f in SIXF])):
        print(f"\n== {title}")
        for j in (0, 1, 2, 5):
            lv = pick_levels(j, base)
            lo, hi = min(lv) - 0.005, max(lv) + 0.005
            rows = []
            for tag, f in sixes:
                w = cf.analyze_constvel(f, center_deg=SIXQ, speeds=lv)[j]
                rows.append((tag, w["B"], w["sd_B"], w["Tc"]))
            for t, r in picks:
                a = fit_range(r[j]["segments"], lo, hi)
                rows.append((f"取放{t}", a["B"], a["sd_B"], a["Tc"]))
            print(f"   J{j}（{min(lv):.2f}～{max(lv):.2f} rad/s，{len(lv)} 檔）  "
                  + "  ".join(f"{tag} {b:.2f}±{s:.2f}/Tc {tc:.2f}" for tag, b, s, tc in rows))
