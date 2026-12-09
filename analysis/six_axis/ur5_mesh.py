# UR5 官方網格（Universal Robots ROS2 Description，BSD-3）的讀取與擺放：只做繪圖，不連線
#   網格不放在這個 repo；預設讀 F:\cluade_code\ur5\meshes\ur5\collision\*.stl（可用環境變數 UR5_MESH_DIR 改）。
#   來源：github.com/UniversalRobots/Universal_Robots_ROS2_Description，meshes/ur5/collision/
#   座標鏈依 urdf/ur_macro.xacro 與 config/ur5/{default_kinematics,visual_parameters}.yaml：
#     base_link_inertia（= 控制器的 base 座標系）→ 各關節 origin(xyz, rpy) → 繞 z 轉 q；
#     網格掛在各 link 上，再套 mesh_offset。wrist_3_link 與 DH 的法蘭座標系相同（verify_against_dh 檢查）。
import os
import struct
import numpy as np

MESH_DIR = os.environ.get("UR5_MESH_DIR", r"F:\cluade_code\ur5\meshes\ur5\collision")

# default_kinematics.yaml（ur5）：(x, y, z, roll, pitch, yaw)
JOINT_ORIGINS = [
    (0, 0, 0.089159, 0, 0, 0),                                   # shoulder_pan  (J0)
    (0, 0, 0, 1.570796327, 0, 0),                                # shoulder_lift (J1)
    (-0.425, 0, 0, 0, 0, 0),                                     # elbow         (J2)
    (-0.39225, 0, 0.10915, 0, 0, 0),                             # wrist_1       (J3)
    (0, -0.09465, -1.941303950897609e-11, 1.570796327, 0, 0),    # wrist_2       (J4)
    (0, 0.0823, -1.688001216681175e-11, 1.570796326589793, np.pi, np.pi),   # wrist_3 (J5)
]
# visual_parameters.yaml（ur5）的 mesh_offset：link 名、檔名、(x, y, z, roll, pitch, yaw)
D = np.pi / 180
MESHES = [
    ("base", (0, 0, 0, 0, 0, 180 * D)),
    ("shoulder", (0, 0, 0, 0, 0, 180 * D)),
    ("upperarm", (0, 0, 0.13585, 90 * D, 0, -90 * D)),
    ("forearm", (0, 0, 0.0165, 90 * D, 0, -90 * D)),
    ("wrist1", (0, 0, -0.093, 90 * D, 0, 0)),
    ("wrist2", (0, 0, -0.095, 0, 0, 0)),
    ("wrist3", (0, 0, -0.0818, 90 * D, 0, 0)),
]


def rpy_xyz(x, y, z, r, p, yw):
    """URDF 的 origin：先平移，旋轉 R = Rz(yaw)·Ry(pitch)·Rx(roll)。"""
    cr, sr, cp, sp, cy, sy = np.cos(r), np.sin(r), np.cos(p), np.sin(p), np.cos(yw), np.sin(yw)
    T = np.eye(4)
    T[:3, :3] = np.array([[cy * cp, cy * sp * sr - sy * cr, cy * sp * cr + sy * sr],
                          [sy * cp, sy * sp * sr + cy * cr, sy * sp * cr - cy * sr],
                          [-sp, cp * sr, cp * cr]])
    T[:3, 3] = (x, y, z)
    return T


def rotz(q):
    T = np.eye(4)
    c, s = np.cos(q), np.sin(q)
    T[:2, :2] = [[c, -s], [s, c]]
    return T


def link_frames(q):
    """回傳 7 個 link 座標系（base_link_inertia、shoulder、upper_arm、forearm、wrist_1、wrist_2、wrist_3），以控制器 base 為準。"""
    T = np.eye(4)
    out = [T]
    for o, qi in zip(JOINT_ORIGINS, q):
        T = T @ rpy_xyz(*o) @ rotz(qi)
        out.append(T)
    return out


def load_stl(path):
    """讀二進位 STL，回傳 (n, 3, 3) 三角形頂點。"""
    with open(path, "rb") as f:
        data = f.read()
    n = struct.unpack("<I", data[80:84])[0]
    rec = np.frombuffer(data[84:84 + 50 * n], dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
    return rec["v"].astype(float)


_CACHE = {}


def link_meshes(mesh_dir=MESH_DIR):
    """各 link 的三角形（已套 mesh_offset，位於 link 座標系）；找不到檔案時回傳 None。"""
    if mesh_dir in _CACHE:
        return _CACHE[mesh_dir]
    try:
        out = []
        for name, off in MESHES:
            tri = load_stl(os.path.join(mesh_dir, name + ".stl"))
            T = rpy_xyz(*off)
            out.append(tri @ T[:3, :3].T + T[:3, 3])
    except OSError:
        out = None
    _CACHE[mesh_dir] = out
    return out


def verify_against_dh(fk_frames, n=200, seed=0):
    """隨機姿態下，比較 wrist_3_link 和 DH 法蘭座標系；回傳 (最大位置差 m, 最大旋轉差)。"""
    rng = np.random.default_rng(seed)
    dp = dr = 0.0
    for _ in range(n):
        q = rng.uniform(-np.pi, np.pi, 6)
        A = link_frames(q)[6]
        B = np.asarray(fk_frames(q)[6])
        dp = max(dp, np.abs(A[:3, 3] - B[:3, 3]).max())
        dr = max(dr, np.abs(A[:3, :3] - B[:3, :3]).max())
    return dp, dr
