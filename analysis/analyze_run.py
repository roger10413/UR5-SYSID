"""
上機資料的離線分析（12/10 起上機程式跑完不再分析，改在本機跑這支）
================================================================

用法（在 repo 根目錄）：
  python analysis/analyze_run.py <資料夾> [<資料夾> ...]
  資料夾可以是一次執行（six_constvel_*、six_velmod_*、pick_place_*、six_warmup_*），
  也可以是裝了這些資料夾的上層（例如 data_1210），會自己往下找。

各種執行做的事（和以前上機程式跑完印的一樣）：
  six_constvel_*：六軸定速 B、Tc（constvel_fit.analyze_constvel）
  six_velmod_*  ：六軸速度調變 J（velmod_fit.analyze_velmod，先扣名目重力；會在資料夾裡寫 *_gcomp.csv）
  pick_place_*  ：動作檢查、搬運段定速 B、Tc，MID／FULL 另做全週期回歸（pick_place_fit）
  six_warmup_*  ：各批 B、B30、溫度、溫升速率，溫度停止條件在哪一批成立（舊紀錄是重播），
                  與當天溫度係數擬合（warmup_fit.temp_coef_report）

取放需要那次的規劃：讀上機時存的 plan.json；舊資料沒有就用上機程式目前的規劃函式重算，
並核對 program.script 完全相同（不同就不分析，避免用錯站點）。這是本資料夾唯一會 import 上機程式的地方（只用規劃函式）。

輸出：<data_MMDD>/analysis/run_summary_<時間戳>/<執行名>.txt，同時印在終端機。
"""

import argparse
import glob
import json
import os
import re
import sys
from datetime import datetime

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(HERE, "lib"))
import constvel_fit as cf      # noqa: E402
import pick_place_fit as ppf   # noqa: E402
import velmod_fit as vf        # noqa: E402
import warmup_fit as wf        # noqa: E402

KINDS = ("six_constvel_", "six_velmod_", "pick_place_", "six_warmup_")
GROUP_DIRS = ("SIX", "PICK", "WARMUP")


def kind_of(name):
    return next((k.rstrip("_") for k in KINDS if name.startswith(k)), None)


def find_runs(paths):
    """展開成一次一次的執行資料夾（依名稱排序、不重複）。"""
    out = []
    for p in paths:
        p = os.path.abspath(p)
        if kind_of(os.path.basename(p)):
            out.append(p)
            continue
        for d in glob.glob(os.path.join(p, "**", "*"), recursive=True):
            if os.path.isdir(d) and kind_of(os.path.basename(d)):
                out.append(d)
    return sorted(set(out), key=lambda d: os.path.basename(d))


def main_csv(run):
    """這次執行的資料檔（資料夾同名的 CSV；不含 *_gcomp.csv）。"""
    cands = [f for f in glob.glob(os.path.join(run, "*.csv")) if not f.endswith("_gcomp.csv")]
    same = [f for f in cands if os.path.splitext(os.path.basename(f))[0] == os.path.basename(run)]
    if same:
        return same[0]
    if len(cands) == 1:
        return cands[0]
    raise FileNotFoundError(f"{run}：找不到唯一的資料 CSV（{len(cands)} 個）")


def payload_kg(name):
    """資料夾名稱裡的負載標記 p130 → 1.30 kg；沒有就回傳 None。"""
    m = re.search(r"_p(\d+)_", name)
    return int(m.group(1)) / 100.0 if m else None


def stage_of(name):
    m = re.search(r"_(quick|mid|full)_\d{8}_\d{6}$", name)
    return m.group(1).upper() if m else None


def pick_plan(run):
    """(moves, poses, windows, 來源說明)。"""
    pj = os.path.join(run, "plan.json")
    if os.path.exists(pj):
        with open(pj, encoding="utf-8") as fh:
            p = json.load(fh)
        return p["moves"], p["poses"], p["windows"], "plan.json"
    stage = stage_of(os.path.basename(run))
    if stage is None:
        raise ValueError("沒有 plan.json，資料夾名稱也看不出 TEST_STAGE")
    sys.path.insert(0, os.path.join(ROOT, "robot"))
    import ur5_pick_place_ident as pp                     # 只用規劃函式（不呼叫 main、不連線）
    moves, poses = pp.plan_pick_place(pp.stage_speeds(stage))
    ps = os.path.join(run, "program.script")
    if not os.path.exists(ps):
        raise ValueError("沒有 plan.json 也沒有 program.script，無法確認站點")
    with open(ps, encoding="utf-8") as fh:
        if fh.read().strip() != pp.build_urscript(moves, poses).strip():
            raise ValueError("沒有 plan.json，而且 program.script 和目前程式的預設站點不同（舊站點？）：不分析")
    return moves, poses, pp.transfer_windows(), "目前程式的規劃（program.script 相同）"


def analyze_six(run, kind):
    csv_path = main_csv(run)
    if kind == "six_constvel":
        return cf.summary_lines("CONSTVEL", cf.analyze_constvel(csv_path))
    kg = payload_kg(os.path.basename(run))
    if kg is None:
        raise ValueError("資料夾名稱沒有負載標記（_p130_），無法扣名目重力")
    return [f"（先扣名目重力，負載 {kg:.2f} kg）"] + cf.summary_lines("VELMOD", vf.analyze_velmod(csv_path, payload_kg=kg))


def analyze_pick(run):
    moves, poses, windows, src = pick_plan(run)
    D, n_cut = ppf.trim_approach(ppf.load_csv(main_csv(run)), poses)
    lines = [f"規劃：{src}；開頭移到 A 上方的 {n_cut} 筆不列入分析"]
    ok, c_lines = ppf.run_check(D, moves, poses, windows)
    lines += ["動作檢查（" + ("全部 OK" if ok else "有 FAIL") + "）"] + c_lines + [""]
    res_t = ppf.analyze_transfer(D, windows)
    res_f = {}
    if stage_of(os.path.basename(run)) != "QUICK":
        kg = payload_kg(os.path.basename(run))
        if kg is None:
            lines.append("（資料夾名稱沒有負載標記，不做全週期回歸）")
        else:
            res_f = ppf.analyze_full_cycle(D, kg, step=2)
    return lines + ppf.summary_lines(res_t, res_f, windows)


def warmup_rule(h):
    """
    暖機停止條件（看溫度）的設定：12/14 起的紀錄（stop_rule = temperature）用那次存的設定，
    之前的紀錄（看 B30）用現在的預設值重播「如果當時用溫度判定，會在哪一批停」。
    """
    if h.get("stop_rule") == "temperature":
        return dict(min_blocks=int(h["min_blocks"]), n_blocks=int(h["n_rate_blocks"]), rate_max=h["temp_rate_max"],
                    joints=tuple(h.get("converge_joints", wf.CONVERGE_JOINTS)), min_seg=int(h.get("min_seg", wf.WARM_MIN_SEG)))
    return dict(min_blocks=wf.WARM_MIN_BLOCKS, n_blocks=wf.RATE_BLOCKS, rate_max=wf.RATE_MAX,
                joints=wf.CONVERGE_JOINTS, min_seg=wf.WARM_MIN_SEG)


def analyze_warmup(run):
    with open(os.path.join(run, "warmup_history.json"), encoding="utf-8") as fh:
        h = json.load(fh)
    hist = h.get("history", [])
    rule = warmup_rule(h)
    fmt = lambda x: f"{x:+5.2f}" if x == x else f"{'—':>5}"           # NaN → —
    lines = [f"結果：{h.get('result', '？')}（{len(hist)} 批）",
             f"{'批':>3}{'分鐘':>7} | " + " ".join(f"{'B' + str(j):>6}" for j in range(6)) + " | "
             + " ".join(f"{'B30_' + str(j):>6}" for j in range(6)) + " | " + " ".join(f"{'T' + str(j):>5}" for j in range(6))
             + " | " + " ".join(f"{'dT' + str(j):>5}" for j in range(6))]
    done_at, why = None, "沒有紀錄"
    for k, r in enumerate(hist):
        rates = wf.temp_rates(hist[:k + 1], rule["n_blocks"])
        b30 = r.get("B30") or wf.compensate(r["B"], r["T"])
        lines.append(f"{r['block']:3d}{r['t_min']:7.1f} | " + " ".join(f"{b:6.2f}" for b in r["B"]) + " | "
                     + " ".join(f"{b:6.2f}" for b in b30) + " | " + " ".join(f"{t:5.1f}" for t in r["T"])
                     + " | " + " ".join(fmt(x) for x in rates))
        ok, why, _ = wf.temperature_settled(hist[:k + 1], **rule)
        if ok and done_at is None:
            done_at = k
    rule_txt = (f"{'、'.join(f'J{j}' for j in rule['joints'])} 最近 {rule['n_blocks']} 批 |dT| < {rule['rate_max']:g} °C/10 分、"
                f"至少 {rule['min_blocks']} 批")
    if h.get("stop_rule") == "temperature":
        src = "這次上機用的設定"
    elif hist and "B30" not in hist[0]:
        src = "12/14 起的停止條件重播（這次上機看的是原始 B；上表 B30 為離線換算）"
    else:
        src = "12/14 起的停止條件重播（這次上機看的是 B30）"
    lines += [f"（dT：最近 {rule['n_blocks']} 批平均溫度的溫升速率 °C/10 分）",
              f"溫度停止條件（{src}：{rule_txt}）："
              + (f"第 {hist[done_at]['block']} 批（{hist[done_at]['t_min']:.1f} 分）判定完成" if done_at is not None
                 else f"這 {len(hist)} 批內不會判定完成（最後一批：{why}）")]
    k_lines, _ = wf.temp_coef_report(hist)
    lines += ["", "當天暖機擬合的 B 溫度係數（暖機只升約 1～3 °C，擬合很粗）："] + k_lines
    return lines


def analyze_one(run):
    kind = kind_of(os.path.basename(run))
    if kind in ("six_constvel", "six_velmod"):
        return analyze_six(run, kind)
    if kind == "pick_place":
        return analyze_pick(run)
    return analyze_warmup(run)


def out_root_of(run):
    parent = os.path.dirname(run)
    return os.path.dirname(parent) if os.path.basename(parent) in GROUP_DIRS else parent


def main(argv=None):
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description="上機資料的離線分析（六軸定速、速度調變、取放、暖機）")
    ap.add_argument("paths", nargs="+", help="一次執行的資料夾，或裝了這些資料夾的上層")
    a = ap.parse_args(argv)
    runs = find_runs(a.paths)
    if not runs:
        print("[錯誤] 找不到 six_constvel_*、six_velmod_*、pick_place_*、six_warmup_* 資料夾")
        return 2
    stamp = f"{datetime.now():%Y%m%d_%H%M%S}"
    n_fail, written = 0, []
    for run in runs:
        name = os.path.basename(run)
        print(f"\n===== {name}")
        try:
            lines = analyze_one(run)
        except Exception as e:                       # noqa: BLE001  一筆失敗不擋住其他筆
            n_fail += 1
            lines = [f"[失敗] {type(e).__name__}: {e}"]
        print("\n".join(lines))
        out_dir = os.path.join(out_root_of(run), "analysis", f"run_summary_{stamp}")
        os.makedirs(out_dir, exist_ok=True)
        path = os.path.join(out_dir, name + ".txt")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
        written.append(path)
    print(f"\n共 {len(runs)} 筆（失敗 {n_fail}），結果存在：")
    for d in sorted({os.path.dirname(p) for p in written}):
        print("  " + d)
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
