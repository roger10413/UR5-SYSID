# 取放情境鑑別（robot/ur5_pick_place_ident.py）的動作動畫：不連線、不動手臂
#   用 sim_pick_place.trajectory 產生和上機相同的關節軌跡，以官方 DH 畫出手臂（左：3D；右：各軸角度變化）。
#   手臂用 UR5 官方網格（ur5_mesh.py）：每段連桿用帶動它的那一軸的顏色（和右邊的角度曲線相同），底座灰色；
#   找不到網格檔時改用依 URDF 尺寸的圓柱，關節外殼上色。
#   執行：python analysis/six_axis/anim_pick_place.py [QUICK|MID|FULL] [倍速] [輸出.gif] [--still 樣本秒數]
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
import ur5_mesh as um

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


# UR5 外型：依官方 URDF 尺寸用圓柱組成（沒有網格檔）。
#   DH 座標系 k 的 z 軸是 J(k) 的轉軸；DH 把肩、肘的側向偏移併成 d4，這裡依 URDF 拆回：
#   上臂在肩軸方向偏 0.13585 m，前臂偏 0.01615 m（= 0.13585 − 0.1197），J3 外殼到 d4 = 0.10915 m 為止。
SHOULDER_OFS, FOREARM_OFS = 0.13585, 0.01615
LINK_COLOR, TOOL_COLOR, BASE_COLOR = "#c9ced6", "#4d4d4d", "#8a8f96"
LIGHT = np.array([0.4, -0.6, 0.7]) / np.linalg.norm([0.4, -0.6, 0.7])


def ur5_parts(q):
    """回傳 [(起點, 終點, 半徑, 顏色, 關節編號或 None)]，關節外殼的顏色和右邊各軸曲線相同。"""
    F = pp.six.fk_frames(q)
    O = [f[:3, 3] for f in F]
    Z = [f[:3, 2] for f in F]

    def seg(k, s0, s1):                               # 沿 J(k) 轉軸、相對 DH 原點 O_k 的一段
        return O[k] + s0 * Z[k], O[k] + s1 * Z[k]

    parts = [
        (*seg(0, 0.0, pp.six.cv.DH_D[0] + 0.03), 0.075, COLORS[0], 0),            # J0 底座
        (*seg(1, -0.005, SHOULDER_OFS + 0.01), 0.075, COLORS[1], 1),             # J1 肩
        (O[1] + SHOULDER_OFS * Z[1], O[2] + SHOULDER_OFS * Z[1], 0.045, LINK_COLOR, None),   # 上臂
        (*seg(2, FOREARM_OFS - 0.01, SHOULDER_OFS + 0.01), 0.062, COLORS[2], 2),  # J2 肘
        (O[2] + FOREARM_OFS * Z[2], O[3] + FOREARM_OFS * Z[2], 0.038, LINK_COLOR, None),     # 前臂
        (*seg(3, FOREARM_OFS - 0.01, pp.six.cv.DH_D[3] + 0.045), 0.045, COLORS[3], 3),       # J3 腕 1
        (*seg(4, -0.012, pp.six.cv.DH_D[4] + 0.045), 0.045, COLORS[4], 4),        # J4 腕 2
        (*seg(5, -0.005, pp.six.cv.DH_D[5]), 0.045, COLORS[5], 5),                # J5 腕 3（到法蘭）
        (*seg(6, 0.0, TOOL), 0.035, TOOL_COLOR, None),                            # 工具
    ]
    return parts


def cylinder_faces(p0, p1, r, n=18):
    """圓柱的側面四邊形與兩端圓面（3D 多邊形清單）及各面法向量。"""
    ax_ = p1 - p0
    L = np.linalg.norm(ax_)
    u = ax_ / L
    a = np.array([1.0, 0, 0]) if abs(u[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = np.cross(u, a); e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    th = np.linspace(0, 2 * np.pi, n + 1)
    ring = np.array([np.cos(t) * e1 + np.sin(t) * e2 for t in th])
    faces, normals = [], []
    for i in range(n):
        faces.append([p0 + r * ring[i], p0 + r * ring[i + 1], p1 + r * ring[i + 1], p1 + r * ring[i]])
        normals.append(0.5 * (ring[i] + ring[i + 1]))
    faces.append([p0 + r * v for v in ring[:-1]]); normals.append(-u)
    faces.append([p1 + r * v for v in ring[:-1]]); normals.append(u)
    return faces, np.array(normals)


def shaded(color, normals):
    from matplotlib.colors import to_rgb
    c = np.array(to_rgb(color))
    k = 0.55 + 0.45 * np.clip(normals @ LIGHT, 0, 1)
    return [tuple(np.clip(c * x, 0, 1)) for x in k]


def main(stage="QUICK", speedup=3.0, fps=15, out=None, still=None):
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
    # 站點、路徑用黑灰色，避免和各軸顏色混淆
    ax.plot(tips[:, 0], tips[:, 1], tips[:, 2], color="0.75", lw=1)
    for name in ("A", "B"):
        P, tip = points(np.radians(poses[name + "_down"]))
        ax.scatter(*tip, s=60, marker="s", color="k" if name == "A" else "w", edgecolors="k")
        ax.text(tip[0], tip[1], tip[2] - 0.08, f"{name}（{'取' if name == 'A' else '放'}）", ha="center")
    trail, = ax.plot([], [], [], color="k", lw=1.2)
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    from matplotlib.colors import to_rgb
    bodies = []
    MESH = um.link_meshes()                           # 官方網格；找不到就退回圓柱外型
    if MESH is not None:                              # 每段連桿用帶動它的那一軸的顏色（底座不動，灰色）
        MESH_COLOR = [np.array(to_rgb(BASE_COLOR))] + [np.array(to_rgb(c)) for c in COLORS]
    else:
        print("找不到 UR5 網格（", um.MESH_DIR, "），改用圓柱外型")
    labels = [ax.text(0, 0, 0, f"J{j}", color=COLORS[j], fontsize=12, fontweight="bold", ha="center",
                      va="center", zorder=1000,       # 3D 圓柱會依深度重設 zorder，標籤要壓在最上面
                      bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=COLORS[j], lw=1))
              for j in range(6)]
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
    if MESH is not None:
        fig.text(0.03, 0.89, "手臂顏色 = 由該軸帶動的部分（例：J1 轉動時，橘色的上臂跟著轉）", fontsize=10)

    def update(i):
        k = idx[i]
        for b in bodies:
            b.remove()
        bodies.clear()
        parts = ur5_parts(Q[k])
        if MESH is not None:                          # 官方網格：全部三角形放進同一個集合，才會逐面依深度排序
            faces, cols = [], []
            for Tl, tri, col in zip(um.link_frames(Q[k]), MESH, MESH_COLOR):
                w = tri @ Tl[:3, :3].T + Tl[:3, 3]
                nrm = np.cross(w[:, 1] - w[:, 0], w[:, 2] - w[:, 0])
                nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-12
                k_ = 0.5 + 0.5 * np.abs(nrm @ LIGHT)      # STL 法向不一定朝外，取絕對值
                faces.append(w); cols.append(np.outer(k_, col))
            p0, p1, r, col, _ = parts[-1]                 # 末端工具仍用圓柱
            tf, tn = cylinder_faces(p0, p1, r)
            pc = Poly3DCollection(list(np.concatenate(faces)) + tf,
                                  facecolors=[tuple(c) for c in np.clip(np.concatenate(cols), 0, 1)] + shaded(col, tn),
                                  edgecolors="none")
            ax.add_collection3d(pc)
            bodies.append(pc)
        for p0, p1, r, col, j in parts:
            if MESH is None:
                faces, nrm = cylinder_faces(p0, p1, r)
                pc = Poly3DCollection(faces, facecolors=shaded(col, nrm), edgecolors="none")
                ax.add_collection3d(pc)
                bodies.append(pc)
            if j is not None:                         # 標籤放在外殼的外側端，避免被連桿擋住
                u = (p1 - p0) / np.linalg.norm(p1 - p0)
                pos = {0: 0.5 * (p0 + p1) + np.array([-0.16, 0.0, 0.0]),
                       4: 0.5 * (p0 + p1) + np.array([0.0, 0.0, 0.10]),
                       5: 0.5 * (p0 + p1) + np.array([0.11, 0.0, 0.0])}.get(j, p1 + 0.06 * u)
                labels[j].set_position_3d(pos)
        tr = tips[: max(1, k // 5)]
        trail.set_data(tr[:, 0], tr[:, 1]); trail.set_3d_properties(tr[:, 2])
        for c in cur:
            c.set_xdata([T[k], T[k]])
        title.set_text(f"t = {T[k]:5.1f} s　{lab[k]}")
        return bodies + labels + [trail, title] + cur

    if still is not None:                             # 只輸出單張靜態圖（檢查外型用）
        i = int(np.argmin(np.abs(T[idx] - still)))
        update(i)
        out = out or os.path.join(os.environ.get("TEMP", "."), f"pick_place_{stage.lower()}_still.png")
        fig.savefig(out, dpi=100)
        plt.close(fig)
        return out, T[-1]
    anim = FuncAnimation(fig, update, frames=len(idx), interval=1000 / fps, blit=False)
    out = out or os.path.join(os.environ.get("TEMP", "."), f"pick_place_{stage.lower()}.gif")
    anim.save(out, writer=PillowWriter(fps=fps))
    plt.close(fig)
    return out, T[-1]


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    args = [a for a in sys.argv[1:]]
    still = None
    if "--still" in args:
        k = args.index("--still"); still = float(args[k + 1]); del args[k:k + 2]
    st = args[0] if len(args) > 0 else "QUICK"
    sp = float(args[1]) if len(args) > 1 else 3.0
    out = args[2] if len(args) > 2 else None
    p, dur = main(st, sp, out=out, still=still)
    print(p, f"{dur:.1f} s")
