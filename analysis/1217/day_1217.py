"""
12/17 上機（暖機第三版第一次、冷機開始；六軸定速 FULL ×2；取放 FULL ×1 夾在兩次六軸中間）的分析。

不另寫新方法，直接用 12/10 的兩支分析程式，只把資料夾換成 data_1217：
1. 暖機溫度（analysis/1210/warmup_thermal_1210.py）：溫度時間線、擬合 T = Teq − (Teq − T0)·exp(−t/τ)、
   第三版停止條件在擬合曲線上的預估 vs 實際停的批數。今天暖機跑到第三版自己判定完成（不是只跑 4 批），
   所以 3b 的重播是真的暖機動作。
2. 取放 vs 六軸（analysis/1210/pick_place_1210.py）：動作檢查、program.script 是否和目前程式相同、
   取放搬運段摩擦、內插到同一時間和六軸比（今天的取放 11:13 前後各有一次六軸，有夾住）。
   這一段會 import robot/ 的 ur5_pick_place_ident、ur5_six_axis_ident 拿站點與規劃（只 import，不執行 main）。

輸出：data_1217/analysis/warmup_thermal_<時間戳>/、data_1217/analysis/pick_vs_six_<時間戳>/（圖檔名沿用 _1210）。
用法：python analysis/1217/day_1217.py [warmup|pick]（不給 = 兩個都跑）
"""
import os
import sys

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "1210"))
DAY = r"F:\cluade_code\ur5\data_1217"


def run_warmup():
    import warmup_thermal_1210 as wt
    wt.DAY_DIR = DAY
    wt.TITLE = "12/17 暖機第三版（冷機開始）與後續量測的溫度時間線"
    wt.STOP_LABEL = "暖機程式實際停止（第三版，看溫升速率）"
    wt.LIVE_LABEL = "第三版：連續時間線第一次成立（同上，暖機中）"
    wt.PNG_NAME = "warmup_thermal_1217.png"
    wt.main()


def run_pick():
    import pick_place_1210 as m
    m.D = DAY
    picks_all = m.csvs("PICK", "pick_place_p130_*")
    print("== 1. 動作檢查（剪掉開頭移到 A 上方那段）")
    for p in picks_all:
        st = m.STAGE_OF(p)
        moves, poses = m.pp.plan_pick_place(m.pp.stage_speeds(st))
        df, k0 = m.trim_approach(m.ppf.load_csv(p), poses)
        ok, lines = m.ppf.run_check(df, moves, poses, m.W)
        print(f"-- {st} {m.hhmm(p)}（剪掉前 {k0} 筆）：{'全部 OK' if ok else '有 FAIL'}")
        print("\n".join("   " + l for l in lines))
    print("\n== 2. 上機的 program.script 和目前程式是否相同")
    for p in picks_all:
        st = m.STAGE_OF(p)
        moves, poses = m.pp.plan_pick_place(m.pp.stage_speeds(st))
        mine = m.pp.build_urscript(moves, poses).strip()
        with open(os.path.join(os.path.dirname(p), "program.script"), encoding="utf-8") as fh:
            theirs = fh.read().strip()
        print(f"   {st} {m.hhmm(p)}：{'相同' if mine == theirs else '不同'}")
    print("\n== 3. 取放 FULL 搬運段（剪掉開頭後）")
    moves, poses = m.pp.plan_pick_place(m.pp.stage_speeds("FULL"))
    picks = []
    for p in [p for p in picks_all if m.STAGE_OF(p) == "FULL"]:
        df, _ = m.trim_approach(m.ppf.load_csv(p), poses)
        r = m.ppf.analyze_transfer(df, m.W)
        picks.append((m.hhmm(p), r, df, p))
        print(f"-- 取放 FULL {m.hhmm(p)}（溫度 " + "、".join(f"J{j} {m.mean_temp(df, j):.1f}" for j in range(6)) + " °C）")
        print("\n".join("   " + l for l in m.ppf.summary_lines(r, {}, m.W)))
    m.compare_pick_six(picks)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "warmup"):
        run_warmup()
    if what in ("all", "pick"):
        run_pick()
