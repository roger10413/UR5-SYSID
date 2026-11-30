# 取放情境鑑別（robot/ur5_pick_place_ident.py）的動作動畫：不連線、不動手臂
#   用 sim_pick_place.trajectory 產生和上機相同的關節軌跡，以官方 DH 畫出手臂（左：3D；右：各軸角度變化）。
#   執行：python analysis/six_axis/anim_pick_place.py [QUICK|MID|FULL] [倍速]
import os, sys, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "robot")); sys.path.insert(0, HERE)
import ur5_pick_place_ident as pp
import sim_pick_place as spp

plt.rcParams["font.sans-serif"] = ["Microsoft JhengHei", "Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
TOOL = pp.six.TOOL_LENGTH_M
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]


def phase_labels(moves, poses, dt=pp.DT, pause=pp.PAUSE_TIME):
    """每個樣本的動作說明，樣本數與 sim_pick_place.trajectory 相同。"""
    xa = pp.flange_pos(poses["A_up"])
    lab = []

    def station(q):
        return "A" if np.linalg.norm(np.array(pp.flange_pos(q))[:2] - np.array(xa)[:2]) < 0.05 else "B"

    def n_of(m):
        if m["kind"] == "dwell":
            return int(round(m["t"] / dt))
        if m["kind"] == "movej":
            lead = np.max(np.abs(np.radians(m["target_deg"]) - np.radians(m["start_deg"])))
            return int(math.ceil(pp.movej_profile(lead, m["v"], m["a"])[0] / dt))
        dz = abs(pp.flange_pos(m["start_deg"])[2] - pp.flange_pos(m["target_deg"])[2])
        return int(math.ceil(pp.movej_profile(dz, m["v"], m["a"])[0] / dt))

    lab += ["停頓"] * int(round(pause / dt))
    for m in moves:
        if m["kind"] == "movej":
            s, e = station(m["start_deg"]), station(m["target_deg"])
            txt = f"搬運 {s}→{e}（movej，帶頭軸 {m['v']:.2f} rad/s）← 量摩擦的段"
        elif m["kind"] == "dwell":
            s = station(m["start_deg"] if "start_deg" in m else m["target_deg"])
            txt = f"{s} 停 {m['t']:.1f} s（代替{'夾取' if s == 'A' else '放置'}，沒有真的夾）"
        else:
            s = station(m["start_deg"])
            down = pp.flange_pos(m["target_deg"])[2] < pp.flange_pos(m["start_deg"])[2]
            txt = f"{s} {'下降' if down else '上升'} {pp.APPROACH_DZ * 100:.0f} cm（movel 直線）"
        lab += [txt] * n_of(m)
        if m["kind"] != "dwell":                      # 同 trajectory：停留後不再加停頓
            lab += ["停頓"] * int(round(pause / dt))
    return lab


def points(q):
    F = pp.six.fk_frames(q)
    P = np.array([f[:3, 3] for f in F])
    tip = F[6][:3, :3] @ np.array([0.0, 0.0, TOOL]) + F[6][:3, 3]
    return P, tip


def main(stage="QUICK", speedup=3.0, fps=15, out=None):
    moves, poses = pp.plan_pick_place(pp.stage_speeds(stage))
    T, Q, QD, _ = spp.trajectory(moves, poses)
    lab = phase_labels(moves, poses)
    assert len(lab) == len(T), (len(lab), len(T))
    step = max(1, int(round(pp.SAMPLE_HZ * speedup / fps)))
    idx = np.arange(0, len(T), step)
    tips = np.array([points(q)[1] for q in Q[::5]])

    fig = plt.figure(figsize=(12.5, 6.2), dpi=80)
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    gs = fig.add_gridspec(6, 2, left=0.55, right=0.97, top=0.88, bottom=0.08, hspace=0.25)
    axs = [fig.add_subplot(gs[j, 1]) for j in range(6)]

    # 3D：桌面、取放點、工具尖端路徑
    ax.plot(tips[:, 0], tips[:, 1], tips[:, 2], color="0.75", lw=1)
    for name in ("A", "B"):
        P, tip = points(np.radians(poses[name + "_down"]))
        ax.scatter(*tip, s=60, marker="s", color="#2ca02c" if name == "A" else "#d62728")
        ax.text(tip[0], tip[1], tip[2] - 0.07, f"{name}（{'取' if name == 'A' else '放'}）", ha="center")
    ax.scatter(0, 0, 0, s=80, color="k")
    ax.text(0, 0, -0.07, "底座", ha="center")
    arm, = ax.plot([], [], [], "-o", color="#1f77b4", lw=4, ms=5)
    tool, = ax.plot([], [], [], "-", color="0.35", lw=3)
    trail, = ax.plot([], [], [], color="#ff7f0e", lw=1.5)
    allp = np.vstack([np.vstack([points(q)[0], points(q)[1][None]]) for q in Q[::50]] + [np.zeros((1, 3))])
    c = 0.5 * (allp.min(0) + allp.max(0)); h = 0.5 * (allp.max(0) - allp.min(0)).max() + 0.05
    ax.set_xlim(c[0] - h, c[0] + h); ax.set_ylim(c[1] - h, c[1] + h); ax.set_zlim(0.0, 2 * h)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]"); ax.set_zlabel("z [m]")
    ax.view_init(elev=18, azim=-70)
    ax.set_position([0.0, 0.0, 0.52, 0.92])

    # 右：各軸角度相對 A 上方的變化
    q0 = np.degrees(Q[0])
    dq = np.degrees(Q) - q0
    cur = []
    jm = [k for k, m in enumerate(moves) if m["kind"] == "movej"]
    for j, a in enumerate(axs):
        a.plot(T, dq[:, j], color=COLORS[j], lw=1.2)
        lo, hi = dq[:, j].min(), dq[:, j].max()
        pad = max(2.0, 0.15 * (hi - lo))
        a.set_ylim(lo - pad, hi + pad); a.set_xlim(T[0], T[-1])
        a.set_ylabel(f"J{j}", rotation=0, labelpad=12, color=COLORS[j], fontsize=11)
        a.tick_params(labelsize=8)
        if j < 5:
            a.set_xticklabels([])
        rng = hi - lo
        a.text(1.01, 0.5, f"{rng:.1f}°", transform=a.transAxes, va="center", fontsize=9)
        cur.append(a.axvline(T[0], color="k", lw=1))
    axs[0].set_title("各軸角度（相對 A 上方）[°]，右側 = 全程變化量", fontsize=10)
    axs[-1].set_xlabel("時間 [s]")
    # 標出 movej 搬運段
    in_mj = np.array([l.startswith("搬運") for l in lab])
    edges = np.flatnonzero(np.diff(np.r_[0, in_mj.astype(int), 0]))
    for s, e in zip(edges[::2], edges[1::2]):
        for a in axs:
            a.axvspan(T[s], T[e - 1], color="#fff2cc", zorder=0)

    title = fig.suptitle("", fontsize=13, x=0.3, ha="center")
    fig.text(0.97, 0.955, f"{stage}　{speedup:g}× 速度　黃底 = movej 搬運段（量摩擦）", ha="right", fontsize=10)

    def update(i):
        k = idx[i]
        P, tip = points(Q[k])
        arm.set_data(P[:, 0], P[:, 1]); arm.set_3d_properties(P[:, 2])
        tool.set_data([P[6, 0], tip[0]], [P[6, 1], tip[1]]); tool.set_3d_properties([P[6, 2], tip[2]])
        tr = tips[: max(1, k // 5)]
        trail.set_data(tr[:, 0], tr[:, 1]); trail.set_3d_properties(tr[:, 2])
        for c in cur:
            c.set_xdata([T[k], T[k]])
        title.set_text(f"t = {T[k]:5.1f} s　{lab[k]}")
        return [arm, tool, trail, title] + cur

    anim = FuncAnimation(fig, update, frames=len(idx), interval=1000 / fps, blit=False)
    out = out or os.path.join(os.environ.get("TEMP", "."), f"pick_place_{stage.lower()}.gif")
    anim.save(out, writer=PillowWriter(fps=fps))
    plt.close(fig)
    return out, T[-1]


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    st = sys.argv[1] if len(sys.argv) > 1 else "QUICK"
    sp = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
    out = sys.argv[3] if len(sys.argv) > 3 else None
    p, dur = main(st, sp, out=out)
    print(p, f"{dur:.1f} s")
