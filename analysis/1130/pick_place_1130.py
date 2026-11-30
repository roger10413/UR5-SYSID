"""11/30 取放情境第一次上機：動作檢查、取放 FULL 的摩擦、和暖機批（六軸定速，同一天）在同一段速度範圍比較。

資料：D:\\cluade_code\\ur5\\data_1130\\{PICK,WARMUP}（雲端 UR5_Data/PICK、UR5_Data/WARMUP）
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

D = r"D:\cluade_code\ur5\data_1130"
PQ = glob.glob(os.path.join(D, "PICK", "pick_place_p130_quick_*", "*.csv"))[0]
PF = glob.glob(os.path.join(D, "PICK", "pick_place_p130_full_*", "*.csv"))[0]
WQ = sorted(glob.glob(os.path.join(D, "WARMUP", "six_warmup_quick_*", "block_*.csv")))
WF = sorted(glob.glob(os.path.join(D, "WARMUP", "six_warmup_full_*", "block_*.csv")))
SIXQ = six.POSES["SIX"]["q_deg"]
W = pp.transfer_windows()


def fit_range(segs, lo, hi):
    """取放定速段：只留 lo ≤ |qd| ≤ hi，正反方向各自回歸再合併（同 analyze_transfer）。"""
    sp = [s for s in segs if s["d"] > 0 and lo <= abs(s["qd_mean"]) <= hi]
    sn = [s for s in segs if s["d"] < 0 and lo <= abs(s["qd_mean"]) <= hi]
    if len(sp) < 3 or len(sn) < 3:
        return None
    bp, cp, sbp, _, _ = pp._fit_direction(sp, +1)
    bn, cn, sbn, _, _ = pp._fit_direction(sn, -1)
    return dict(B=0.5 * (bp + bn), sd_B=0.5 * np.hypot(sbp, sbn), Tc=0.5 * (cp + cn), n=(len(sp), len(sn)))


if __name__ == "__main__":
    print("== 1. 動作檢查")
    for name, path, stage in (("QUICK", PQ, "QUICK"), ("FULL", PF, "FULL")):
        moves, poses = pp.plan_pick_place(pp.stage_speeds(stage))
        ok, lines = pp.run_check(path, moves, poses, W)
        print(f"-- {name}：{'全部 OK' if ok else '有 FAIL'}")
        print("\n".join("   " + l for l in lines))

    print("\n== 2. 上機的 program.script 和目前程式是否相同")
    for name, path, stage in (("QUICK", PQ, "QUICK"), ("FULL", PF, "FULL")):
        moves, poses = pp.plan_pick_place(pp.stage_speeds(stage))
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

    print("\n== 4. 取放 FULL vs 暖機最後一批（重疊速度範圍）")
    rt = pp.analyze_transfer(PF, W)
    print(f"   {'軸':>3}{'速度範圍':>16}{'取放 B':>10}{'±':>7}{'暖機 B':>10}{'±':>7}{'差':>8}{'取放 Tc':>9}{'暖機 Tc':>9}")
    for j in (0, 1, 2, 5):
        segs = rt[j]["segments"]
        vmin, vmax = min(abs(s["qd_mean"]) for s in segs), max(abs(s["qd_mean"]) for s in segs)
        levels = [v for v in sorted(set(six.SPEED_LEVELS) & set([0.05, 0.08, 0.12, 0.16, 0.20]))
                  if vmin - 1e-3 <= v <= vmax + 1e-3]
        lo, hi = min(levels) - 0.005, max(levels) + 0.005
        a = fit_range(segs, lo, hi)
        w = six.analyze_constvel(WF[-1], center_deg=SIXQ, speeds=levels)[j]
        print(f"   J{j} {min(levels):.2f}～{max(levels):.2f} rad/s {a['B']:9.3f}{a['sd_B']:7.3f}{w['B']:10.3f}{w['sd_B']:7.3f}"
              f"{(a['B'] / w['B'] - 1) * 100:+7.1f}%{a['Tc']:9.3f}{w['Tc']:9.3f}   段數 {a['n']}")
