"""
12/10 暖機的溫度：冷機開始要多久才接近熱平衡、看 B30 的停止條件（第二版）為什麼太早停、看溫度的停止條件（第三版）會在哪裡停。

資料：F:\\cluade_code\\ur5\\data_1210（暖機每批 block_*.csv、六軸定速、取放），自動從資料夾抓；另讀其他天的暖機紀錄重播。
1. 溫度時間線：當天每次量測的關節溫度（約 1 秒一點）依時間接起來。暖機每批的開始時刻 = 暖機開始 + t_min − 該批長度。
   每個 FULL 暖機開始一個「場次」，到下一個 FULL 暖機開始前為止（12/10：上午、下午）。
2. 溫度擬合 T(t) = Teq − (Teq − T0)·exp(−t/τ)，t = 暖機開始後的分鐘，每個場次、每軸各擬合一次；
   場次內溫升 < MIN_RISE_C 的不擬合（已接近平衡，τ 定不出來）。時間線混了暖機、六軸、取放與中間的空檔
   （動作、發熱都不同），擬合只是估計；點之間不獨立（約 1 秒一點），統計標準誤沒有意義，只列殘差 rms。
3. 第三版停止條件（warmup_fit.temperature_settled，與上機程式同一個函式、同一組設定）重播：
   a. 各次暖機紀錄（warmup_history.json）：第幾批會判定完成；
   b. 連續時間線：從暖機開始每一批的長度切一段（虛擬批，取該段平均溫度；資料不到一半的段跳過），
      第幾段會判定完成、那時離擬合的平衡溫度多遠、之後到場次結束還升多少。
4. 圖 warmup_thermal_1210.png 與 summary.txt，存在 data_1210/analysis/warmup_thermal_<時間戳>/：
   左 J0 溫度（有擬合的場次畫擬合線）；中 判定軸 J0～J2 的最大溫升速率（虛擬批）與門檻；
   右 J0 原始 B（0.05～0.20 rad/s，未換算）：暖機每批與六軸 FULL。三格的 x 都是「暖機開始後 [分]」；
   垂直線：實線 = 暖機程式實際停止（第二版，看 B30），虛線 = 第三版估計停止（虛擬批重播）。
"""
import glob
import json
import os
import sys
from datetime import datetime, timedelta

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "analysis", "lib"))
import constvel_fit as cf  # noqa: E402
import warmup_fit as wf  # noqa: E402
sys.path.insert(0, os.path.join(ROOT, "analysis", "health"))
import health_index as hx  # noqa: E402  B 與健康指標同一套（run_indicators）

DATA = r"F:\cluade_code\ur5"
DAY_DIR = os.path.join(DATA, "data_1210")
FS = 125.0                   # RTDE 取樣率 [Hz]
STEP = 125                   # 時間線每 125 筆取一點（約 1 秒）
MIN_RISE_C = 2.0             # 場次內溫升小於這個不擬合
KINDS = (("six_warmup_", "暖機"), ("six_constvel_", "六軸"), ("pick_place_", "取放"))
SESSION_COLORS = (hx.COL["series"], "#e8711a", "#6a3d9a", "#2a9d8f")


def kind_of(name):
    return next((k for p, k in KINDS if name.startswith(p)), None)


def read_temps(path, step=STEP):
    """
    CSV → (相對時間 [s]（第一筆 = 0）, 六軸溫度 (N, 6) [°C], 整個檔案的長度 [s])，每 step 筆取一點。
    溫度非有限值或低於 TEMP_MIN_VALID_C 設成 NaN（同暖機程式）。讀不到時間或溫度欄 → (None, None, None)。
    """
    import pandas as pd
    cols = ["timestamp"] + [f"joint_temp_{j}" for j in range(6)]
    df = pd.read_csv(path, usecols=lambda c: c in cols)
    if any(c not in df for c in cols):
        return None, None, None
    ts = np.array(pd.to_numeric(df["timestamp"], errors="coerce"), dtype=float)
    T = np.array(df[cols[1:]].apply(pd.to_numeric, errors="coerce"), dtype=float)     # 可寫的副本
    T[~(np.isfinite(T) & (T >= hx.TEMP_MIN_VALID_C))] = np.nan
    ok = np.isfinite(ts)
    ts, T = ts[ok], T[ok]
    if ts.size < 2:
        return None, None, None
    return (ts - ts[0])[::step], T[::step], float(ts[-1] - ts[0])


def load_history(d):
    with open(os.path.join(d, "warmup_history.json"), encoding="utf-8") as fh:
        return json.load(fh)


def measurements(day_dir):
    """
    當天每次量測：[dict(name, kind, path, t_end 或 t_start, block)]。暖機每批一筆，t_end = 資料夾時間 + t_min
    （t_min = 第一次送出到該批結束的分鐘；送出前的準備只有幾秒）；其他量測 t_start = 資料夾時間。
    """
    out = []
    for d in sorted(glob.glob(os.path.join(day_dir, "**", "*_20??????_??????"), recursive=True)):
        name, kind = os.path.basename(d), kind_of(os.path.basename(d))
        t0 = hx.folder_time(name)
        if not os.path.isdir(d) or kind is None or t0 is None:
            continue
        if kind == "暖機":
            if not os.path.isfile(os.path.join(d, "warmup_history.json")):
                continue
            for b in load_history(d)["history"]:
                f = os.path.join(d, f"block_{int(b['block']):02d}.csv")
                if os.path.isfile(f):
                    out.append(dict(name=name, kind=kind, path=f, block=int(b["block"]),
                                    t_end=t0 + timedelta(minutes=float(b["t_min"]))))
                else:
                    print(f"   [注意] {name} 第 {b['block']} 批找不到 {os.path.basename(f)}，時間線略過這一批")
        else:
            f = os.path.join(d, name + ".csv")
            if os.path.isfile(f):
                out.append(dict(name=name, kind=kind, path=f, block=None, t_start=t0))
    return out


def timeline(day_dir):
    """當天的溫度時間線：回傳 (時刻 datetime 陣列, 溫度 (N, 6), 量測清單（含 t_start、dur）)，依時間排序。"""
    tt, TT, meas = [], [], []
    for m in measurements(day_dir):
        rel, T, dur = read_temps(m["path"])
        if rel is None:
            print(f"   [注意] {os.path.basename(m['path'])} 讀不到時間或溫度欄，略過")
            continue
        m["dur"] = dur
        if "t_start" not in m:
            m["t_start"] = m["t_end"] - timedelta(seconds=dur)
        tt += [m["t_start"] + timedelta(seconds=float(s)) for s in rel]
        TT.append(T)
        meas.append(m)
    order = np.argsort(np.array(tt, dtype="datetime64[us]"), kind="stable")
    return np.array(tt)[order], np.vstack(TT)[order], sorted(meas, key=lambda m: m["t_start"])


def sessions(day_dir):
    """每個 FULL 暖機開始一個場次，到下一個 FULL 暖機開始前。回傳 [dict(dir, start, end, hist, result)]。"""
    dirs = sorted((d for d in glob.glob(os.path.join(day_dir, "**", "six_warmup_full_*"), recursive=True)
                   if os.path.isfile(os.path.join(d, "warmup_history.json"))), key=lambda d: hx.folder_time(os.path.basename(d)))
    out = []
    for i, d in enumerate(dirs):
        h = load_history(d)
        end = hx.folder_time(os.path.basename(dirs[i + 1])) if i + 1 < len(dirs) else datetime.max
        out.append(dict(dir=d, start=hx.folder_time(os.path.basename(d)), end=end, hist=h["history"],
                        result=str(h.get("result", ""))))
    return out


def fexp(x, teq, t0, tau):
    return teq - (teq - t0) * np.exp(-x / tau)


def fit_exp(x, y):
    """溫度對時間擬合 fexp；溫升 < MIN_RISE_C 或擬合失敗 → None。回傳 dict(teq, t0, tau, rms)。"""
    from scipy.optimize import curve_fit
    ok = np.isfinite(y)
    x, y = x[ok], y[ok]
    if x.size < 30 or y[-60:].mean() - y[:60].mean() < MIN_RISE_C:
        return None
    try:
        p, _ = curve_fit(fexp, x, y, p0=(y[-1] + 2.0, y[0], 30.0), maxfev=20000)
    except RuntimeError:
        return None
    teq, t0, tau = (float(v) for v in p)
    if not (np.isfinite(tau) and tau > 0):
        return None
    return dict(teq=teq, t0=t0, tau=tau, rms=float(np.sqrt(np.mean((y - fexp(x, *p)) ** 2))))


def minutes_to(f, d):
    """擬合曲線從 0 分到離平衡 d °C 要幾分鐘（一開始就在 d 以內 → 0）。"""
    return f["tau"] * np.log(max((f["teq"] - f["t0"]) / d, 1.0))


def virtual_blocks(tmin, T, blk):
    """暖機開始後的時間線（分）每 blk 分切一段，取平均溫度；資料不到該段一半的跳過（量測之間的空檔）。history 格式。"""
    hist = []
    need = 0.5 * blk * 60.0 / (STEP / FS)
    for a in np.arange(0.0, float(np.nanmax(tmin)), blk):
        m = (tmin >= a) & (tmin < a + blk)
        if m.sum() >= need:
            hist.append(dict(t_min=float(a + blk), T=[float(v) for v in np.nanmean(T[m], axis=0)]))
    return hist


def first_settled(hist):
    """第三版停止條件（lib 預設 = 上機程式設定）第一次成立的批（0 起算）與說明；不成立 → (None, 最後一批的說明)。"""
    why = ""
    for k in range(len(hist)):
        ok, why, _ = wf.temperature_settled(hist[:k + 1])
        if ok:
            return k, why
    return None, why


def six_full_points(day_dir):
    """當天六軸 FULL：J0 的 B（health_index 的 0.05～0.20 回歸，未換算）與回歸段的時間中點。"""
    out = []
    win = cf.window_bounds(cf.SIX_POSE_DEG)
    for r in hx.find_runs(DATA):
        if os.path.normcase(r["day_dir"]) != os.path.normcase(day_dir):
            continue
        ind = hx.run_indicators(r["path"])
        arr = hx.load_arrays(r["path"])
        segs = hx.plateau_segments(arr, 0, hx.FIT_SPEEDS, win[0][0], win[0][1], cf.K_AXIS[0])
        ts = arr["timestamp"]
        idx = np.concatenate([s["idx"] for s in segs]) if segs else np.arange(len(ts))
        t_mid = r["t0"] + timedelta(seconds=float(np.nanmean(ts[idx]) - ts[np.isfinite(ts)][0]))
        out.append(dict(t=t_mid, tag=r["t0"].strftime("%H:%M"), B=ind[0]["B"], T=ind[0]["T_fit"]))
    return out


def replay_histories(log):
    """3a. 各次暖機紀錄（所有 data_*）重播第三版停止條件。"""
    log(f"\n== 3a. 第三版停止條件重播在各次暖機紀錄上（J0～J2 最近 {wf.RATE_BLOCKS} 批 |溫升速率| < {wf.RATE_MAX:g} °C/10 分、"
        f"至少 {wf.WARM_MIN_BLOCKS} 批）")
    for w in hx.find_warmups(DATA):
        hist = load_history(os.path.dirname(w["path"]))["history"]
        k, why = first_settled(hist)
        log(f"-- {os.path.basename(os.path.dirname(w['path']))}（當時結果：{w['result']}；{len(hist)} 批）")
        for i, b in enumerate(hist):
            r = wf.temp_rates(hist[:i + 1])
            log(f"   第 {b['block']} 批 {b['t_min']:5.1f} 分  T " + " ".join(f"{t:5.2f}" for t in b["T"][:3])
                + "  速率 J0～J2 " + " ".join("  —  " if not np.isfinite(x) else f"{x:+5.2f}" for x in r[:3]))
        log("   → " + (f"第 {hist[k]['block']} 批判定完成" if k is not None else f"這 {len(hist)} 批內不會判定完成（最後一批：{why}）"))


def main():
    out_dir = os.path.join(DAY_DIR, "analysis", f"warmup_thermal_{datetime.now():%Y%m%d_%H%M%S}")
    os.makedirs(out_dir, exist_ok=True)
    lines = []

    def log(s=""):
        print(s)
        lines.append(s)

    notes = hx.read_notes(DAY_DIR)
    tt, TT, meas = timeline(DAY_DIR)
    sess = sessions(DAY_DIR)
    sixes = six_full_points(DAY_DIR)
    log(f"== 1. 溫度時間線：{len(meas)} 段量測、{len(tt)} 點（約 1 秒一點）；室溫（health_notes）"
        f"{notes.get('room_temp_c', '未記錄')} °C")
    for m in meas:
        which = "" if m["block"] is None else f" 第 {m['block']} 批"
        log(f"   {m['t_start']:%H:%M:%S}  {m['kind']}{which}  {m['dur'] / 60:5.1f} 分  {os.path.basename(m['path'])}")

    data = []
    for i, s in enumerate(sess):
        sel = np.array([s["start"] <= x < s["end"] for x in tt])
        tmin = np.array([(x - s["start"]).total_seconds() / 60.0 for x in tt[sel]])
        T = TT[sel]
        hist = s["hist"]
        blk = float(np.median(np.diff([b["t_min"] for b in hist]))) if len(hist) >= 2 else 7.0 / 3.0
        vb = virtual_blocks(tmin, T, blk)
        k3, why3 = first_settled(vb)
        rates = np.array([wf.temp_rates(vb[:k + 1]) for k in range(len(vb))]) if vb else np.zeros((0, 6))
        v2_stop = float(hist[-1]["t_min"]) if hist and s["result"].startswith("暖機完成") else None
        fits = {j: fit_exp(tmin, T[:, j]) for j in range(6)}
        label = f"{s['start']:%H:%M} 開始（第一批 J0 {hist[0]['T'][0]:.1f} °C）" if hist else f"{s['start']:%H:%M} 開始"
        log(f"\n== 場次 {i + 1}：{label}，時間線到 {tmin.max():.0f} 分（暖機程式結果：{s['result']}）")
        log("   2. 溫度擬合 T = Teq − (Teq − T0)·exp(−t/τ)（t = 暖機開始後的分鐘）")
        log(f"   {'軸':<3}{'T0':>7}{'Teq':>7}{'τ [分]':>9}{'離平衡 1 °C':>12}{'0.5 °C':>8}{'殘差 rms':>10}")
        for j in range(6):
            f = fits[j]
            if f is None:
                rise = np.nanmean(T[-60:, j]) - np.nanmean(T[:60, j])
                log(f"   J{j}  溫升 {rise:+.2f} °C（< {MIN_RISE_C:g}）或擬合失敗：不擬合")
                continue
            log(f"   J{j}{f['t0']:7.1f}{f['teq']:7.1f}{f['tau']:9.0f}{minutes_to(f, 1.0):10.0f} 分"
                f"{minutes_to(f, 0.5):6.0f} 分{f['rms']:9.2f}")
        log(f"   3b. 第三版停止條件重播在暖機後連續時間線上（每 {blk:.2f} 分一段，{len(vb)} 段；"
            f"12/10 暖機僅 {len(hist)} 批，之後為六軸 FULL／取放等量測，僅供參考）：")
        if k3 is None:
            log(f"      這段時間內不會判定完成（最後一段：{why3}）")
        else:
            t3 = vb[k3]["t_min"]
            t3_dt = s["start"] + timedelta(minutes=t3)
            at_kind = next((m["kind"] for m in meas if m["t_start"] <= t3_dt <= m["t_start"] + timedelta(seconds=m["dur"])), "空檔")
            rest = np.array(vb[-1]["T"][:3]) - np.array(vb[k3]["T"][:3])
            log(f"      第 {k3 + 1} 段（{t3:.1f} 分，落在「{at_kind}」）判定完成：{why3}")
            log(f"      之後到 {vb[-1]['t_min']:.0f} 分，J0～J2 又升 " + " ".join(f"{x:+.2f}" for x in rest) + " °C")
            gap = [f"J{j} {f['teq'] - fexp(t3, f['teq'], f['t0'], f['tau']):.2f}" for j, f in fits.items() if f and j < 3]
            if gap:
                log("      判定完成時離擬合的平衡溫度：" + "、".join(gap) + " °C")
        if v2_stop is not None:
            msg = [f"J{j} {f['teq'] - fexp(v2_stop, f['teq'], f['t0'], f['tau']):.2f}" for j, f in fits.items() if f and j < 3]
            log(f"   暖機程式（看 B30）實際在 {v2_stop:.1f} 分判定完成" + ("；那時離擬合的平衡溫度：" + "、".join(msg) + " °C" if msg else ""))
        six_here = [p for p in sixes if s["start"] <= p["t"] < s["end"]]
        if six_here:
            log("   J0 原始 B：暖機每批 " + " ".join(f"{b['B'][0]:.2f}" for b in hist) + "；六軸 FULL "
                + " ".join(f"{p['tag']} {p['B']:.2f}（{p['T']:.1f} °C）" for p in six_here))
        data.append(dict(label=label, color=SESSION_COLORS[i % len(SESSION_COLORS)], tmin=tmin, T=T, fits=fits, vb=vb,
                         rates=rates, k3=k3, v2=v2_stop, hist=hist, blk=blk,
                         six=[((p["t"] - s["start"]).total_seconds() / 60.0, p["B"]) for p in six_here]))

    replay_histories(log)
    png = os.path.join(out_dir, "warmup_thermal_1210.png")
    plot(data, png)
    log(f"\n圖：{png}")
    with open(os.path.join(out_dir, "summary.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def plot(data, out_png):
    """
    三格共用 x（暖機開始後 [分]）。暖機程式實際停止（第二版）一律畫紅色實線：12/10 兩場都在第 4 批（9.3 分），
    時刻相同只畫一次；第三版估計停止畫場次顏色的虛線。各條線的時刻寫在中格頂端。
    """
    from matplotlib.lines import Line2D
    plt = hx._setup_mpl()
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.6), sharex=True)
    xmax = max(float(d["tmin"].max()) for d in data)
    crit = hx.COL["crit"]
    v2s = sorted({round(d["v2"], 1) for d in data if d["v2"] is not None})
    for v in v2s:
        n = sum(1 for d in data if d["v2"] is not None and round(d["v2"], 1) == v)
        for ax in axes:
            ax.axvline(v, color=crit, lw=1.4)
        axes[1].text(v, 0.98, f" {v:.1f} 分" + (f"（{n} 場）" if n > 1 else ""), transform=axes[1].get_xaxis_transform(),
                     color=crit, ha="left", va="top", fontsize=9.5)
    for d in data:
        c = d["color"]
        axes[0].plot(d["tmin"], d["T"][:, 0], ls="none", marker=".", ms=2, color=c, label=d["label"])
        f = d["fits"][0]
        if f:
            xx = np.linspace(0.0, xmax, 300)
            axes[0].plot(xx, fexp(xx, f["teq"], f["t0"], f["tau"]), color=c, lw=1.2, ls="--",
                         label=f"擬合：τ = {f['tau']:.0f} 分、平衡 {f['teq']:.1f} °C")
            axes[0].axhline(f["teq"], color=c, lw=0.8, ls=":")
        if len(d["vb"]):
            tv = np.array([b["t_min"] for b in d["vb"]])
            mr = np.max(np.abs(d["rates"][:, :3]), axis=1)          # 任一判定軸缺值 → NaN（不畫，同判定時當成缺資料）
            axes[1].plot(tv, mr, color=c, lw=1.8, marker="o", ms=4)
        hb = d["hist"]
        axes[2].plot([b["t_min"] - d["blk"] / 2 for b in hb], [b["B"][0] for b in hb], ls="none", marker="o", ms=6,
                     mfc="white", mec=c, mew=1.5)
        if d["six"]:
            axes[2].plot([p[0] for p in d["six"]], [p[1] for p in d["six"]], ls="none", marker="o", ms=8, color=c)
        if d["k3"] is not None:
            t3 = d["vb"][d["k3"]]["t_min"]
            for ax in axes:
                ax.axvline(t3, color=c, lw=1.4, ls="--")
            axes[1].text(t3, 0.91, f" {t3:.1f} 分", transform=axes[1].get_xaxis_transform(), color=c, ha="left", va="top",
                         fontsize=9.5)                               # 比實際停止的標示低一行，時刻接近時不重疊
    axes[1].axhline(wf.RATE_MAX, color=crit, lw=1.2, ls=":")
    axes[1].text(0.5, wf.RATE_MAX, f"門檻 {wf.RATE_MAX:g}", transform=axes[1].get_yaxis_transform(), color=crit,
                 ha="left", va="top", fontsize=10)
    axes[0].set_title("J0 溫度", loc="left")
    axes[0].set_ylabel("°C")
    axes[1].set_title(f"判定軸 J0～J2 最大溫升速率（每段約 {data[0]['blk']:.1f} 分、最近 {wf.RATE_BLOCKS} 段）", loc="left", fontsize=11)
    axes[1].set_ylabel("°C / 10 分")
    axes[1].set_ylim(bottom=0)
    axes[2].set_title("J0 B（0.05～0.20，未換算）：空心＝暖機每批、實心＝六軸 FULL", loc="left", fontsize=11)
    axes[2].set_ylabel("B [N·m·s/rad]")
    for ax in axes:
        ax.set_xlabel("暖機開始後 [分]")
        ax.set_xlim(-2, xmax + 2)
        ax.grid(True, axis="y", color=hx.COL["grid"], lw=0.8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    gray = hx.COL["ink2"]
    h, _ = axes[0].get_legend_handles_labels()
    h += [Line2D([], [], color=crit, lw=1.4, label="暖機程式實際停止（第二版，看 B30）"),
          Line2D([], [], color=gray, lw=1.4, ls="--", label="第三版時間線重播首次成立（含暖機後量測）")]
    axes[0].legend(handles=h, loc="lower right", frameon=True, facecolor="white", edgecolor="none", framealpha=1.0,
                   fontsize=9.5, markerscale=5)                      # 白底：垂直線不穿過文字
    fig.suptitle("12/10 暖機與後續量測的溫度時間線")
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
