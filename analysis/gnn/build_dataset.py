"""GNN 雛形：把上機資料整理成「每 0.2 秒一筆、每筆六個關節節點」的資料集。

讀 data_MMDD/{SIX,WARMUP,PICK} 底下所有 FULL 的 CSV（自動抓資料夾，不寫死檔名；quick 不收），
每 25 筆（125 Hz → 0.2 秒）取平均，壓掉電流漣波。輸出一個 npz 到
F:/cluade_code/ur5/gnn/dataset_<時間戳>.npz，給 gnn_proto.py 用。

每個節點（關節）的原始特徵：q、qd、target_qd、target_qdd、joint_temp、target_moment；
目標：actual_current。另外記每一筆屬於哪一個「檢查單位」（一個 CSV，例如一次六軸、一批暖機）。

用法：python analysis/gnn/build_dataset.py [資料根目錄]
"""
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

DATA_ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(r"F:\cluade_code\ur5")
OUT_DIR = DATA_ROOT / "gnn"
WIN = 25                      # 125 Hz × 0.2 s
KINDS = ("SIX", "WARMUP", "PICK")
RAW_FEATS = ("q", "qd", "tqd", "tqdd", "temp", "tmom")


def find_csvs(root):
    """回傳 [(day, kind, run, csv_path)]；只收 full，六軸只收定速（constvel）。"""
    out = []
    for day_dir in sorted(root.glob("data_*")):
        if not re.fullmatch(r"data_\d{4}", day_dir.name):
            continue
        for kind in KINDS:
            kdir = day_dir / kind
            if not kdir.is_dir():
                continue
            for run_dir in sorted(p for p in kdir.iterdir() if p.is_dir()):
                name = run_dir.name
                if "_full_" not in name:
                    continue
                if kind == "SIX" and "constvel" not in name:
                    continue
                if kind == "WARMUP":
                    csvs = sorted(run_dir.glob("block_*.csv"))
                else:
                    csvs = [run_dir / f"{name}.csv"]
                for c in csvs:
                    if c.is_file():
                        out.append((day_dir.name[5:], kind, name, c))
    return out


def load_windows(csv_path):
    cols = ["target_speed_fraction"]
    for j in range(6):
        cols += [f"actual_q_{j}", f"actual_qd_{j}", f"target_qd_{j}", f"target_qdd_{j}",
                 f"joint_temp_{j}", f"target_moment_{j}", f"actual_current_{j}"]
    df = pd.read_csv(csv_path, usecols=cols)
    n = len(df) // WIN
    if n == 0:
        return None
    a = df.to_numpy(dtype=np.float64)[: n * WIN]
    idx = {c: i for i, c in enumerate(df.columns)}
    frac = a[:, idx["target_speed_fraction"]].reshape(n, WIN)
    ok = np.all(frac > 0.999, axis=1)          # 滑桿不是 100% 的窗口丟掉
    X = np.empty((n, 6, len(RAW_FEATS)))
    Y = np.empty((n, 6))
    for j in range(6):
        for k, f in enumerate(("actual_q", "actual_qd", "target_qd", "target_qdd",
                               "joint_temp", "target_moment")):
            X[:, j, k] = a[:, idx[f"{f}_{j}"]].reshape(n, WIN).mean(axis=1)
        Y[:, j] = a[:, idx[f"actual_current_{j}"]].reshape(n, WIN).mean(axis=1)
    # 窗口內 target_qd 換方向的（過零）不要，摩擦力矩的符號在窗口內不一致
    tqd = np.stack([a[:, idx[f"target_qd_{j}"]].reshape(n, WIN) for j in range(6)], axis=1)
    flips = np.any((tqd.max(axis=2) > 1e-4) & (tqd.min(axis=2) < -1e-4), axis=1)
    keep = ok & ~flips
    return X[keep].astype(np.float32), Y[keep].astype(np.float32), int(n), int(keep.sum())


def main():
    t0 = time.time()
    items = find_csvs(DATA_ROOT)
    print(f"找到 {len(items)} 個 CSV")
    Xs, Ys, cid = [], [], []
    checks = []
    for i, (day, kind, run, path) in enumerate(items):
        r = load_windows(path)
        if r is None:
            continue
        X, Y, n_all, n_keep = r
        Xs.append(X)
        Ys.append(Y)
        cid.append(np.full(len(X), len(checks), dtype=np.int32))
        checks.append({"day": day, "kind": kind, "run": run, "file": path.name,
                       "n_windows": n_keep, "n_dropped": n_all - n_keep})
        print(f"[{i + 1}/{len(items)}] {day} {kind:6s} {run} {path.name}: {n_keep} 筆（丟 {n_all - n_keep}）",
              flush=True)
    X = np.concatenate(Xs)
    Y = np.concatenate(Ys)
    C = np.concatenate(cid)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / f"dataset_{time.strftime('%Y%m%d_%H%M%S')}.npz"
    np.savez_compressed(out, X=X, Y=Y, check=C, raw_feats=np.array(RAW_FEATS),
                        checks=json.dumps(checks, ensure_ascii=False))
    print(f"共 {len(X)} 筆、{len(checks)} 個檢查單位 → {out}（{time.time() - t0:.0f} 秒）")


if __name__ == "__main__":
    main()
