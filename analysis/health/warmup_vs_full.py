# -*- coding: utf-8 -*-
"""
暖機尾段 vs 六軸定速 FULL：暖機批能不能拿來算健康指標的 Tc、B30
================================================================

不連線、不動手臂：只讀已存好的上機資料。

★ 為什麼要比
   暖機程式（ur5_six_axis_warmup.py）的每一批就是一小段六軸定速：同一個姿態 SIX、同一條路徑、同一個角度窗口，
   速度 0.05～0.20 五檔先升後降 —— 和健康指標 Tc、B30 的回歸速度（health_index.FIT_SPEEDS）完全一樣。
   如果暖機最後幾批的 Tc、B30 和緊接著的六軸 FULL 一樣，每天就多出幾次重複、MDC 估得更準。
   τ02 不行：暖機沒有 0.02 rad/s。

★ 怎麼比
   每一天（有暖機 FULL 且結果是「暖機完成」或「達最長時間」）：
   - 暖機尾段 = 最後 N_TAIL 批的平均；FULL = 同一天暖機之後、算數的六軸定速 FULL 的平均。
   - 每批、每次都用 health_index 同一套算法（run_indicators → compensated，換算到 30 °C）。
   - 差 = 尾段 / FULL − 1，和 health_index 算的 MDC（基準 < 3 天時是同日重複估的下限）比。
   另外印出暖機批之間的變異係數與每批漂移，看尾段是不是還在變。

★ 判讀
   各軸的差都在 MDC 內、而且跨天方向不固定 → 可以考慮把暖機尾段併進每天的值（要改 hi 版本）。
   有軸的差超過 MDC 且每天同方向 → 不能併；暖機尾段只能當另一條數列、和自己比。
   暖機批比 FULL 早、也比較冷，溫度、時間、動作前後順序的影響在這裡分不開。

★ 用法（在 repo 根目錄）
   python analysis/health/warmup_vs_full.py
   選項：--data-root（預設同 health_index）、--out-root（預設 <data-root>\\health）、--n-tail（預設 3）、--no-plot
   輸出：<out-root>\\warmup_vs_full_<時間戳>\\ warmup_vs_full.csv（每天 × 每軸 × 指標）、blocks.csv（每批、每次的值）、
         summary.txt、warmup_vs_full_<日期>.png
   六軸 FULL 會用 health_index 上一次輸出的 health_record.csv 當快取（CSV 沒變就不重算）；暖機批每批約 10 秒。
"""

import argparse
import csv
import glob
import json
import math
import os
import sys
from datetime import datetime, timedelta

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import health_index as hx   # noqa: E402

N_TAIL = 3
HIS_CMP = ("Tc", "B")          # τ02 不比：暖機沒有 0.02 rad/s
NAN = float("nan")


# ============================================================
# 找資料
# ============================================================

def find_warmup_days(data_root):
    """暖機 FULL（結果是暖機完成或達最長時間）→ [dict(day, t0, result, dir, blocks=[(批號, csv, 結束時刻), …])]。"""
    out = []
    for w in hx.find_warmups(data_root):
        if not w["result"].startswith(hx.WARM_OK):
            continue
        d = os.path.dirname(w["path"])
        with open(w["path"], encoding="utf-8") as fh:
            hist = {int(h["block"]): h for h in json.load(fh).get("history", [])}
        blocks = []
        for p in sorted(glob.glob(os.path.join(d, "block_*.csv"))):
            try:
                k = int(os.path.basename(p)[6:-4])
            except ValueError:
                continue
            t_min = hx._fnum(hist.get(k, {}).get("t_min"))
            t_end = w["t0"] + timedelta(minutes=t_min) if math.isfinite(t_min) else None
            blocks.append((k, p, t_end))
        if blocks:
            out.append(dict(day=w["t0"].date().isoformat(), t0=w["t0"], result=w["result"], dir=d,
                            blocks=sorted(blocks)))
    return out


def fulls_for_warmup(wd, days, rows):
    """
    這次暖機之後、同一天下一次暖機開始之前、算數的六軸 FULL。
    12/10 午餐時關機、下午重新暖機：上午的暖機只和上午的 FULL 比，下午的只和下午的比。
    """
    nxt = min([w["t0"] for w in days if w["day"] == wd["day"] and w["t0"] > wd["t0"]], default=None)
    out = []
    for r in rows:
        if r["day"] != wd["day"] or not int(r["eligible"]):
            continue
        t = datetime.strptime(f"{r['day']} {r['time']}", "%Y-%m-%d %H:%M:%S")
        if t > wd["t0"] and (nxt is None or t < nxt):
            out.append(r)
    return out


def full_rows(data_root, out_root, log=print):
    """所有六軸定速 FULL → health_index 的紀錄列（有快取就用快取）。"""
    runs = hx.find_runs(data_root)
    warmups, logs = hx.find_warmups(data_root), hx.log_times(data_root)
    cache, _ = hx.load_cache(out_root)
    k_str = "/".join(f"{k:g}" for k in hx.six.K_AXIS)
    rows = []
    for r in runs:
        st = os.stat(r["path"])
        raw = cache.get(hx.cache_key(r["run_id"], st.st_size, st.st_mtime, k_str))
        if raw is None:
            log(f"  計算 {r['run_id']} …")
            raw = hx.run_indicators(r["path"])
        notes = hx.read_notes(r["day_dir"])
        ok, why = hx.eligibility(r, warmups, logs, notes)
        rows.extend(hx.make_rows(r, raw, ok, why, notes))
    return rows


# ============================================================
# 比較（純函式，可離線測試）
# ============================================================

def compare(tail_vals, full_vals, mdc, mean_base):
    """
    尾段各批的值、FULL 各次的值（同一軸、同一指標、已換算）→ dict(tail, full, diff_pct, mdc_pct, over)。
    mdc、mean_base 來自 health_index.baseline_table；over = |差| > MDC（MDC 算不出來時為 None）。
    """
    t = np.array([x for x in tail_vals if math.isfinite(x)], float)
    f = np.array([x for x in full_vals if math.isfinite(x)], float)
    tail = float(t.mean()) if t.size else NAN
    full = float(f.mean()) if f.size else NAN
    diff = 100.0 * (tail / full - 1.0) if (t.size and f.size and full) else NAN
    mdc_pct = 100.0 * mdc / mean_base if (math.isfinite(mdc) and math.isfinite(mean_base) and mean_base) else NAN
    over = None if not (math.isfinite(diff) and math.isfinite(mdc_pct)) else bool(abs(diff) > mdc_pct)
    return dict(tail=tail, full=full, diff_pct=diff, mdc_pct=mdc_pct, over=over, n_tail=int(t.size), n_full=int(f.size))


def block_stats(vals):
    """暖機各批的值（依批號）→ (變異係數 %, 每批漂移 % = 線性斜率 ÷ 平均)；不到 2 批回傳 NaN。"""
    v = np.array([x for x in vals if math.isfinite(x)], float)
    if v.size < 2 or not v.mean():
        return NAN, NAN
    cv_ = 100.0 * v.std(ddof=1) / v.mean()
    slope = np.polyfit(np.arange(v.size), v, 1)[0] if v.size >= 3 else (v[-1] - v[0])
    return float(cv_), float(100.0 * slope / v.mean())


# ============================================================
# 主流程
# ============================================================

def analyze(data_root, out_root, n_tail=N_TAIL, plot=True, now=None, log=print):
    now = now or datetime.now()
    days = find_warmup_days(data_root)
    if not days:
        raise hx.HealthDataError(f"{data_root} 沒有「暖機完成／達最長時間」的暖機 FULL（six_warmup_full_*）")
    rows = full_rows(data_root, out_root, log=log)
    daily = hx.daily_table(rows)
    base = {(b["series"], b["joint"], b["hi"]): b for b in hx.baseline_table(daily)}

    out_dir = os.path.join(out_root, f"warmup_vs_full_{now:%Y%m%d_%H%M%S}")
    os.makedirs(out_dir, exist_ok=True)
    results, block_rows, L = [], [], []
    L.append(f"暖機尾段 vs 六軸定速 FULL（{hx.HI_VERSION} 同一套算法，換算到 30 °C）  產生時間 {now:%Y-%m-%d %H:%M}")
    L.append(f"資料根目錄 {data_root}；暖機尾段 = 最後 {n_tail} 批；MDC 來自 health_index（基準 < 3 天為同日重複估的下限）")

    for wd in days:
        fulls = fulls_for_warmup(wd, days, rows)
        if not fulls:
            L.append(f"\n■ {wd['day']}：暖機之後沒有算數的六軸 FULL，跳過")
            continue
        sk = hx.series_key(fulls[0])
        log(f"  {wd['day']}：暖機 {len(wd['blocks'])} 批 …")
        per_block = []
        for k, p, t_end in wd["blocks"]:
            raw = hx.run_indicators(p)
            vals = {j: hx.compensated(raw[j], j) for j in range(6)}
            per_block.append((k, t_end, raw, vals))
            for j in range(6):
                block_rows.append(dict(day=wd["day"], source=f"block_{k:02d}", time=t_end.strftime("%H:%M:%S") if t_end else "",
                                       joint=j, T_fit=raw[j]["T_fit"], Tc_30=vals[j]["Tc_30"], B_30=vals[j]["B_30"],
                                       n_fit=min(raw[j]["n_fit_pos"], raw[j]["n_fit_neg"])))
        for r in fulls:
            block_rows.append(dict(day=r["day"], source=r["run_id"], time=r["time"], joint=int(r["joint"]),
                                   T_fit=hx._fnum(r["T_fit"]), Tc_30=hx._fnum(r["Tc_30"]), B_30=hx._fnum(r["B_30"]),
                                   n_fit=min(int(hx._fnum(r["n_fit_pos"])), int(hx._fnum(r["n_fit_neg"])))))
        tail = per_block[-n_tail:]
        L.append(f"\n■ {wd['day']}  {hx.series_name(sk)}；暖機 {wd['t0']:%H:%M} 開始、{len(per_block)} 批（{wd['result']}）；"
                 f"尾段 = 第 {tail[0][0]}～{tail[-1][0]} 批；FULL {len(fulls) // 6} 次（"
                 + "、".join(sorted({r['time'][:5] for r in fulls})) + "）")
        for hi in HIS_CMP:
            L.append(f"\n  {hx.HI_LABEL[hi]}（{hx.HI_UNIT[hi]}）")
            L.append("   軸   尾段平均   FULL平均    差%   MDC%  超出   批間CV%  每批漂移%   溫度 尾段/FULL")
            for j in range(6):
                b = base.get((sk, j, hi), {})
                c = compare([v[j][f"{hi}_30"] for _, _, _, v in tail],
                            [hx._fnum(r[f"{hi}_30"]) for r in fulls if int(r["joint"]) == j],
                            b.get("mdc", NAN), b.get("mean", NAN))
                cv_, drift = block_stats([v[j][f"{hi}_30"] for _, _, _, v in per_block])
                t_tail = hx._mean_finite([raw[j]["T_fit"] for _, _, raw, _ in tail])
                t_full = hx._mean_finite([hx._fnum(r["T_fit"]) for r in fulls if int(r["joint"]) == j])
                judged = j in hx.JUDGE[hi]
                mark = "—" if c["over"] is None else ("超出" if c["over"] else "")
                L.append(f"   J{j}{'' if judged else '*'} {c['tail']:9.3f} {c['full']:9.3f} {c['diff_pct']:+6.1f} "
                         f"{c['mdc_pct']:6.1f}  {mark:4} {cv_:8.1f} {drift:+9.2f}   {t_tail:5.1f}/{t_full:5.1f}")
                results.append(dict(day=wd["day"], robot=sk[0], payload_kg=sk[1], hi=hi, joint=j, judged=int(judged),
                                    **c, block_cv_pct=cv_, block_drift_pct=drift, T_tail=t_tail, T_full=t_full,
                                    mdc_kind=b.get("kind", "")))
        if plot:
            _plot_day(wd, per_block, n_tail, fulls, base, sk, os.path.join(out_dir, f"warmup_vs_full_{wd['day'].replace('-', '')}.png"))

    L.append("\n  * = 這個指標的這一軸不參與判定（只記錄）。差 = 尾段 / FULL − 1。")
    L.append("  暖機批比 FULL 早、也比較冷：溫度、時間、動作順序的影響分不開；要看多天的差是不是同方向。")
    _write_csv(os.path.join(out_dir, "warmup_vs_full.csv"), results)
    _write_csv(os.path.join(out_dir, "blocks.csv"), block_rows)
    with open(os.path.join(out_dir, "summary.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    log("\n".join(L))
    log(f"\n輸出：{out_dir}")
    return out_dir, results


def _write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def _plot_day(wd, per_block, n_tail, fulls, base, sk, out_png):
    """每個指標一列、每軸一格：暖機各批（尾段實心）與 FULL 各次，FULL 平均 ± MDC 灰帶；x = 時刻。"""
    plt = hx._setup_mpl()
    import matplotlib.dates as mdates
    fig, axs = plt.subplots(len(HIS_CMP), 6, figsize=(21, 7.5), sharex=True)
    tail_ks = {k for k, _, _, _ in per_block[-n_tail:]}
    for r_, hi in enumerate(HIS_CMP):
        for j in range(6):
            ax = axs[r_, j]
            xs_b = [t for _, t, _, _ in per_block]
            ys_b = [v[j][f"{hi}_30"] for _, _, _, v in per_block]
            fr = [r for r in fulls if int(r["joint"]) == j]
            xs_f = [datetime.strptime(f"{r['day']} {r['time']}", "%Y-%m-%d %H:%M:%S") for r in fr]
            ys_f = [hx._fnum(r[f"{hi}_30"]) for r in fr]
            fmean = float(np.nanmean(ys_f)) if ys_f else NAN
            b = base.get((sk, j, hi), {})
            if math.isfinite(fmean) and math.isfinite(b.get("mdc", NAN)):
                ax.axhspan(fmean - b["mdc"], fmean + b["mdc"], color=hx.COL["band"], zorder=0,
                           label="FULL mean ± MDC" if (r_, j) == (0, 0) else None)
                ax.axhline(fmean, color=hx.COL["ink2"], lw=1, ls="--", zorder=1)
            for (k, t, _, _), y in zip(per_block, ys_b):
                if t is None:
                    continue
                filled = k in tail_ks
                ax.plot([t], [y], "o", ms=7, mfc=hx.COL["series"] if filled else "white", mec=hx.COL["series"],
                        mew=1.5, zorder=3, label=("warm-up tail" if filled else "warm-up block")
                        if (r_, j) == (0, 0) and (filled and k == max(tail_ks) or (not filled and k == 1)) else None)
            ax.plot(xs_f, ys_f, "s", ms=8, color=hx.COL["ink"], zorder=3, label="six-axis FULL" if (r_, j) == (0, 0) else None)
            judged = j in hx.JUDGE[hi]
            ax.set_title(f"J{j} {hx.HI_LABEL[hi]}" + ("" if judged else " (log)"), fontsize=12,
                         color=hx.COL["ink"] if judged else hx.COL["ink2"])
            ax.grid(True, color=hx.COL["grid"], lw=0.8)
            ax.xaxis.set_major_locator(mdates.MinuteLocator(byminute=(0, 15, 30, 45)))
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
            if j == 0:
                ax.set_ylabel(f"{hx.HI_LABEL[hi]} at 30 °C [{hx.HI_UNIT[hi]}]")
    fig.legend(loc="upper center", ncol=4, frameon=False, fontsize=11, bbox_to_anchor=(0.5, 1.0))
    fig.suptitle(f"Warm-up blocks vs six-axis FULL, {wd['day']}", y=1.04, fontsize=14)
    fig.tight_layout()
    fig.savefig(out_png, dpi=140, bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description="暖機尾段 vs 六軸定速 FULL（健康指標 Tc、B30）")
    ap.add_argument("--data-root")
    ap.add_argument("--out-root")
    ap.add_argument("--n-tail", type=int, default=N_TAIL)
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args(argv)
    data_root = a.data_root or hx.default_data_root()
    out_root = a.out_root or os.path.join(data_root, "health")
    try:
        analyze(data_root, out_root, n_tail=a.n_tail, plot=not a.no_plot)
    except hx.HealthDataError as e:
        print(f"[停止] {e}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
