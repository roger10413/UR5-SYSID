"""GNN 概念驗證第二版：留一天交叉驗證，只負責訓練並存下每一筆的預測（評估交給 evaluate.py）。

和 gnn_proto.py 的差別：
- 把「沒看過的那一天」的預測整份存起來（每個模型、每個 seed 一個 [N, 6] 陣列），
  之後換偵測統計量、模擬故障、溫度分析都不用重訓。
- 模型改成都給控制器模型力矩 target_moment（＋phys），比較重點放在「圖」與「溫度」：
    linear+phys        各軸分開的最小平方（對照組，物理味最重）
    indep+phys         同一個節點網路，不傳訊息（各軸獨立）
    gnn+phys           同一個節點網路，沿機械鏈 J0-J1-…-J5 傳訊息（鄰居平均）
    gat+phys           全連接圖上的多頭注意力（計畫書 PI-GAT 的 GAT 部分；注意力自己學哪幾軸相關）
    fullmlp+phys       六軸特徵全部串起來的 MLP（不用圖、但看得到所有軸）
    *-temp             不給關節溫度（溫度消融：看冷機會不會被判成摩擦偏大）
- 偵測統計量、模擬故障都在 evaluate.py。

電流本身不當輸入，所以某一軸的電流變化只會出現在那一軸的殘差（所有模型都一樣）。

用法：python analysis/gnn/train_lodo.py [dataset.npz] [--epochs 30] [--seeds 2] [--threads 8] [--models a,b]
輸出：F:/cluade_code/ur5/gnn/lodo_<時間戳>/preds.npz、train_log.csv、meta.json
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gnn_proto as gp  # noqa: E402  只用它的 Scaler、NodeNet、FullMLP、linear_fit_predict、latest、MOVE_EPS、CHAIN

ROOT = gp.ROOT
# 名稱: (模型家族, 給 target_moment, 給溫度)
MODELS = {
    "linear+phys": ("linear", True, True),
    "linear+phys-temp": ("linear", True, False),
    "linear+phys+Tint": ("linear", True, "int"),   # 加 sign·T、qd·T：讓庫倫、黏滯摩擦隨溫度變（線性才表達得出溫度效應）
    "indep+phys": ("indep", True, True),
    "indep+phys-temp": ("indep", True, False),
    "gnn+phys": ("gnn", True, True),
    "gnn+phys-temp": ("gnn", True, False),
    "gat+phys": ("gat", True, True),
    "fullmlp+phys": ("fullmlp", True, True),
}


def features(X, phys, temp):
    """連續特徵順序和 gnn_proto 相同：sin q、cos q、qd、target_qdd、（溫度）、（target_moment）。"""
    q, qd, tqd, tqdd, tmp, tmom = (X[..., k] for k in range(6))
    sgn = np.sign(tqd) * (np.abs(tqd) > gp.MOVE_EPS)
    cont = [np.sin(q), np.cos(q), qd, tqdd]
    if temp:
        cont.append(tmp)
    if phys:
        cont.append(tmom)
    if temp == "int":
        t0 = tmp - 30.0                       # 以 30 °C 為參考（和健康指標相同）
        cont += [sgn * t0, qd * t0]
    return np.stack(cont, axis=-1).astype(np.float32), sgn.astype(np.float32)


class GATNet(nn.Module):
    """六個關節節點、全連接圖的多頭注意力（等同 Transformer encoder，關節編號 one-hot 已在輸入）。"""

    def __init__(self, fin, h=64, layers=3, heads=4):
        super().__init__()
        self.enc = nn.Sequential(nn.Linear(fin, h), nn.SiLU(), nn.Linear(h, h))
        layer = nn.TransformerEncoderLayer(h, heads, dim_feedforward=2 * h, dropout=0.0,
                                           activation="gelu", batch_first=True)
        self.att = nn.TransformerEncoder(layer, num_layers=layers, enable_nested_tensor=False)
        self.head = nn.Sequential(nn.Linear(h, h), nn.SiLU(), nn.Linear(h, 1))

    def forward(self, x):
        return self.head(self.att(self.enc(x))).squeeze(-1)


def build(family, fin):
    if family == "gnn":
        return gp.NodeNet(fin, gp.CHAIN)
    if family == "indep":
        return gp.NodeNet(fin, None)
    if family == "gat":
        return GATNet(fin)
    return gp.FullMLP(fin)


def train(family, xtr, ytr, epochs, seed):
    """和 gnn_proto.train_torch 相同的訓練設定（AdamW 2e-3、cosine、batch 1024、MSE）。"""
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = build(family, xtr.shape[-1])
    opt = torch.optim.AdamW(model.parameters(), lr=2e-3, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, epochs)
    xt, yt = torch.from_numpy(xtr), torch.from_numpy(ytr)
    n, bs = len(xt), 1024
    tot = float("nan")
    for _ in range(epochs):
        perm = torch.randperm(n)
        tot = 0.0
        model.train()
        for i in range(0, n, bs):
            b = perm[i:i + bs]
            loss = nn.functional.mse_loss(model(xt[b]), yt[b])
            opt.zero_grad()
            loss.backward()
            opt.step()
            tot += loss.item() * len(b)
        sched.step()
        tot /= n
    model.eval()
    return model, tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset", nargs="?")
    ap.add_argument("--epochs", type=int, default=30)
    ap.add_argument("--seeds", type=int, default=2)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--models", default=",".join(MODELS))
    ap.add_argument("--into", help="把預測加進這個既有的 lodo 資料夾（同一份資料集），不另開新資料夾")
    args = ap.parse_args()
    torch.set_num_threads(args.threads)
    names = [m for m in args.models.split(",") if m]
    bad = [m for m in names if m not in MODELS]
    if bad:
        raise SystemExit(f"不認得的模型：{bad}；可用 {list(MODELS)}")

    path = Path(args.dataset) if args.dataset else gp.latest("gnn/dataset_*.npz")
    d = np.load(path, allow_pickle=False)
    X, Y, C = d["X"], d["Y"].astype(np.float64), d["check"]
    checks = pd.DataFrame(json.loads(str(d["checks"])))
    day = checks["day"].to_numpy()[C]
    days = sorted(checks["day"].unique())
    print(f"資料 {path.name}：{len(X)} 筆、{len(checks)} 個檢查單位、天 {days}；模型 {names}", flush=True)

    preds, log = {}, []
    if args.into:
        out = Path(args.into)
        meta = json.loads((out / "meta.json").read_text(encoding="utf-8"))
        if Path(meta["dataset"]).resolve() != path.resolve():
            raise SystemExit(f"--into 的資料集是 {meta['dataset']}，和這次的 {path} 不同")
        old = np.load(out / "preds.npz")
        preds = {k: old[k] for k in old.files}
        log = pd.read_csv(out / "train_log.csv").to_dict("records")
        meta["models"] = list(dict.fromkeys(meta["models"] + names))
    else:
        out = ROOT / "gnn" / f"lodo_{time.strftime('%Y%m%d_%H%M%S')}"
        out.mkdir(parents=True)
        meta = {"dataset": str(path), "epochs": args.epochs, "seeds": args.seeds, "models": names,
                "days": days, "move_eps": gp.MOVE_EPS}
    (out / "meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")

    for seed in range(args.seeds):
        for name in names:
            family, phys, temp = MODELS[name]
            if family == "linear" and seed > 0:
                continue                                   # 線性沒有隨機性
            cont, sgn = features(X, phys, temp)
            P = np.full(Y.shape, np.nan, dtype=np.float32)
            for test_day in days:
                t0 = time.time()
                tr, te = day != test_day, day == test_day
                if family == "linear":
                    P[te] = gp.linear_fit_predict(cont[tr], sgn[tr], Y[tr], cont[te], sgn[te])
                    loss = float("nan")
                else:
                    sc = gp.Scaler().fit(cont[tr], Y[tr])
                    xtr, xte = sc.x(cont[tr], sgn[tr]), sc.x(cont[te], sgn[te])
                    ytr = ((Y[tr] - sc.ym) / sc.ys).astype(np.float32)
                    model, loss = train(family, xtr, ytr, args.epochs, seed)
                    P[te] = gp.predict_torch(model, xte) * sc.ys + sc.ym
                dt = time.time() - t0
                log.append({"seed": seed, "model": name, "test_day": test_day, "train_loss": loss, "sec": dt})
                print(f"seed {seed} {name:17s} 測試 {test_day} 訓練損失 {loss:.4f} {dt:6.1f} 秒", flush=True)
            preds[f"{name}__s{seed}"] = P
            np.savez_compressed(out / "preds.npz", **preds)        # 每做完一個模型就存，中斷也不會全丟
            pd.DataFrame(log).to_csv(out / "train_log.csv", index=False)
    print(f"輸出：{out}")


if __name__ == "__main__":
    main()
