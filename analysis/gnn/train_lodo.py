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
    pi-phys            只有物理骨幹：g·target_moment/k + Tc(T)·sign + B(T)·qd + o（各軸參數，梯度訓練）
    pigat-l0／l01／l03／l1  物理骨幹＋GAT 修正；物理損失 λ = 0／0.1／0.3／1（λ 越大越逼物理項解釋電流）
    piindep-l1         物理骨幹＋各軸獨立網路修正，λ = 1
    piq-*              同上，物理項多 Madsen 2020 的速度二次項 D·|qd|·qd
  PI 模型學到的 Tc、B、溫度係數存在 pi_params.csv（和 hi-v2 的物理鑑別值對照）。
- 偵測統計量、模擬故障都在 evaluate.py。

電流本身不當輸入，所以某一軸的電流變化只會出現在那一軸的殘差（所有模型都一樣）。

用法：python analysis/gnn/train_lodo.py [dataset.npz] [--epochs 30] [--seeds 2] [--threads 8] [--models a,b] [--device auto]
輸出：<資料根目錄>/gnn/lodo_<時間戳>/preds.npz、train_log.csv、meta.json
資料根目錄預設 F:/cluade_code/ur5，環境變數 UR5_DATA_ROOT 可改（Colab 上指到雲端硬碟）；
要有 gnn/dataset_*.npz 與 health/health_*/health_record.csv。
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
DEV = torch.device("cpu")      # main() 依 --device 設定（Colab 上用 cuda）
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
    # 物理骨幹＋網路修正（PI：physics-informed），見 PINet
    "pi-phys": ("pi", True, True),
    "pigat-l0": ("pi", True, True),
    "pigat-l01": ("pi", True, True),
    "pigat-l03": ("pi", True, True),
    "pigat-l1": ("pi", True, True),
    "piindep-l1": ("pi", True, True),
    # 物理項多一個 Madsen 2020 的速度二次項 D·|qd|·qd（piq-*）
    "piq-phys": ("pi", True, True),
    "piqgat-l0": ("pi", True, True),
    "piqgat-l01": ("pi", True, True),
    "piqgat-l03": ("pi", True, True),
    "piqgat-l1": ("pi", True, True),
}
# PI 模型：(網路修正用的骨幹, 物理損失權重 λ, 有沒有速度二次項)；骨幹 None = 只有物理項
PI_CFG = {
    "pi-phys": (None, 0.0, False),
    "pigat-l0": ("gat", 0.0, False),
    "pigat-l01": ("gat", 0.1, False),
    "pigat-l03": ("gat", 0.3, False),
    "pigat-l1": ("gat", 1.0, False),
    "piindep-l1": ("indep", 1.0, False),
    "piq-phys": (None, 0.0, True),
    "piqgat-l0": ("gat", 0.0, True),
    "piqgat-l01": ("gat", 0.1, True),
    "piqgat-l03": ("gat", 0.3, True),
    "piqgat-l1": ("gat", 1.0, True),
}
T_REF = 30.0              # 溫度參考（和健康指標相同）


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
    model = build(family, xtr.shape[-1]).to(DEV)
    opt = torch.optim.AdamW(model.parameters(), lr=2e-3, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, epochs)
    xt, yt = torch.from_numpy(xtr).to(DEV), torch.from_numpy(ytr).to(DEV)
    n, bs = len(xt), 1024
    tot = float("nan")
    for _ in range(epochs):
        perm = torch.randperm(n, device=DEV)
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


def predict(model, x):
    with torch.no_grad():
        return torch.cat([model(torch.from_numpy(x[i:i + 8192]).to(DEV)).cpu()
                          for i in range(0, len(x), 8192)]).numpy()


def health_priors():
    """物理項的初始值：最近一次 health_record 合格量測的 k、Tc_30/k [A]、B_30/k [A·s/rad]（各軸平均）。"""
    rec = pd.read_csv(gp.latest("health/health_*/health_record.csv"))
    rec = rec[rec["eligible"].astype(str).str.lower().isin(["true", "1"])]
    k = np.array([float(s.split("/")[int(j)]) for s, j in zip(rec["k_axis"].astype(str), rec["joint"])])
    g = rec.assign(k=k).groupby("joint")
    K = g["k"].mean().reindex(range(6)).to_numpy()
    tc = (g["Tc_30"].mean() / g["k"].mean()).reindex(range(6)).to_numpy()
    b = (g["B_30"].mean() / g["k"].mean()).reindex(range(6)).to_numpy()
    return K, tc, np.clip(b, 0.05, None)          # 手腕 B 有時很小或負，給個下限當初值


def phys_inputs(X, K):
    """物理項用的原始量（不標準化）：target_moment/k [A]、運動方向、實際速度 [rad/s]、溫度 − 30 °C。"""
    q, qd, tqd, tqdd, tmp, tmom = (X[..., k] for k in range(6))
    sgn = np.sign(tqd) * (np.abs(tqd) > gp.MOVE_EPS)
    return np.stack([tmom / K, sgn, qd, tmp - T_REF], axis=-1).astype(np.float32)


def _inv_softplus(v):
    v = torch.as_tensor(np.asarray(v, dtype=np.float32)).clamp_min(1e-4)
    return torch.log(torch.expm1(v))


class PINet(nn.Module):
    """物理骨幹＋網路修正。

    電流 i_j = g_j·target_moment_j/k_j + Tc_j(T)·sign(target_qd) + B_j(T)·qd + o_j + r_j
      Tc_j(T) = Tc_j·(1 + ct_j·ΔT)，ct_j ∈ (−5, 5) %/°C
      B_j(T)  = B_j·(1 + cb_j·ΔT)，cb_j ∈ (−5, 0) %/°C（黏滯越熱越小，Madsen 2020）
      Tc_j、B_j 用 softplus 保證 ≥ 0；r_j 是網路修正（GAT 或各軸獨立網路，輸出 × 該軸電流標準差）。
    quad=True 時黏滯項改成 (B_j·qd + D_j·|qd|·qd)·(1 + cb_j·ΔT)：Madsen 2020 的速度二次項，
      D 不限正負（Madsen 的 UR5e 是負的＝凹），溫度係數和黏滯共用。
    物理損失：λ·mean((r/σ)²)，逼模型盡量用物理項解釋電流，網路只補物理解釋不了的部分。
    """

    def __init__(self, fin, backbone, tc0, b0, ys, quad=False):
        super().__init__()
        self.quad = quad
        self.d = nn.Parameter(torch.zeros(6))              # quad=False 時不用（不進最佳化器）
        self.tc = nn.Parameter(_inv_softplus(tc0))
        self.b = nn.Parameter(_inv_softplus(b0))
        self.ct = nn.Parameter(torch.zeros(6))
        self.cb = nn.Parameter(torch.full((6,), -1.386))     # sigmoid = 0.2 → 初值 −1 %/°C
        self.g = nn.Parameter(torch.ones(6))
        self.o = nn.Parameter(torch.zeros(6))
        self.register_buffer("ys", torch.as_tensor(np.asarray(ys, dtype=np.float32)))
        self.net = build(backbone, fin) if backbone else None

    def coefs(self):
        return (nn.functional.softplus(self.tc), nn.functional.softplus(self.b),
                0.05 * torch.tanh(self.ct), -0.05 * torch.sigmoid(self.cb))

    def forward(self, x, p):
        tc, b, ct, cb = self.coefs()
        dT = p[..., 3]
        qd = p[..., 2]
        visc = b * qd + (self.d * qd.abs() * qd if self.quad else 0.0)
        phys = self.g * p[..., 0] + tc * (1 + ct * dT) * p[..., 1] + (1 + cb * dT) * visc + self.o
        r = self.net(x) * self.ys if self.net is not None else torch.zeros_like(phys)
        return phys, r

    def params_table(self, K):
        tc, b, ct, cb = (t.detach().cpu().numpy() for t in self.coefs())
        d = self.d.detach().cpu().numpy() if self.quad else np.full(6, np.nan)
        return [{"joint": j, "Tc_A": tc[j], "B_A_s_rad": b[j], "Tc_Nm": tc[j] * K[j], "B_Nm_s_rad": b[j] * K[j],
                 "D_A_s2_rad2": d[j], "D_Nm_s2_rad2": d[j] * K[j],
                 "ct_pct_per_C": 100 * ct[j], "cb_pct_per_C": 100 * cb[j],
                 "gain_tmom": float(self.g[j].detach()), "offset_A": float(self.o[j].detach())} for j in range(6)]


def train_pi(name, xtr, ptr, ytr, ys, priors, epochs, seed):
    backbone, lam, quad = PI_CFG[name]
    torch.manual_seed(seed)
    np.random.seed(seed)
    K, tc0, b0 = priors
    model = PINet(xtr.shape[-1], backbone, tc0, b0, ys, quad).to(DEV)
    phys_params = [model.tc, model.b, model.ct, model.cb, model.g, model.o] + ([model.d] if quad else [])
    opt = torch.optim.AdamW([
        {"params": phys_params, "lr": 1e-2, "weight_decay": 0.0},
        {"params": model.net.parameters() if model.net is not None else [], "lr": 2e-3, "weight_decay": 1e-4},
    ])
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, epochs)
    xt, pt = torch.from_numpy(xtr).to(DEV), torch.from_numpy(ptr).to(DEV)
    yt = torch.from_numpy(ytr.astype(np.float32)).to(DEV)
    yst = model.ys
    n, bs = len(xt), 1024
    tot = float("nan")
    for _ in range(epochs):
        perm = torch.randperm(n, device=DEV)
        tot = 0.0
        model.train()
        for i in range(0, n, bs):
            b = perm[i:i + bs]
            phys, r = model(xt[b], pt[b])
            fit = (((phys + r - yt[b]) / yst) ** 2).mean()
            loss = fit + lam * ((r / yst) ** 2).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
            tot += fit.item() * len(b)
        sched.step()
        tot /= n
    model.eval()
    return model, tot


def predict_pi(model, x, p):
    with torch.no_grad():
        out = []
        for i in range(0, len(x), 8192):
            phys, r = model(torch.from_numpy(x[i:i + 8192]).to(DEV), torch.from_numpy(p[i:i + 8192]).to(DEV))
            out.append((phys + r).cpu().numpy())
        return np.concatenate(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset", nargs="?")
    ap.add_argument("--epochs", type=int, default=30)
    ap.add_argument("--seeds", type=int, default=2)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--models", default=",".join(MODELS))
    ap.add_argument("--into", help="把預測加進這個既有的 lodo 資料夾（同一份資料集），不另開新資料夾")
    ap.add_argument("--outdir", help="新資料夾建在這裡（預設 F:/cluade_code/ur5/gnn/；試跑時指到暫存資料夾）")
    ap.add_argument("--device", default="auto", help="auto（有 GPU 就用）、cpu、cuda")
    args = ap.parse_args()
    torch.set_num_threads(args.threads)
    global DEV
    DEV = torch.device("cuda" if args.device == "auto" and torch.cuda.is_available()
                       else "cpu" if args.device == "auto" else args.device)
    print(f"裝置：{DEV}" + (f"（{torch.cuda.get_device_name(0)}）" if DEV.type == "cuda" else ""), flush=True)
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
        out = (Path(args.outdir) if args.outdir else ROOT / "gnn") / f"lodo_{time.strftime('%Y%m%d_%H%M%S')}"
        out.mkdir(parents=True)
        meta = {"dataset": str(path), "epochs": args.epochs, "seeds": args.seeds, "models": names,
                "days": days, "move_eps": gp.MOVE_EPS}
    (out / "meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")

    priors = health_priors()
    pin = phys_inputs(X, priors[0])
    pi_path = out / "pi_params.csv"
    pi_rows = pd.read_csv(pi_path).to_dict("records") if pi_path.exists() else []
    for seed in range(args.seeds):
        for name in names:
            family, phys, temp = MODELS[name]
            if family == "linear" and seed > 0:
                continue                                   # 線性沒有隨機性
            cont, sgn = features(X, phys, temp)
            P = np.full(Y.shape, np.nan, dtype=np.float32)
            pi_rows = [r for r in pi_rows if not (r["model"] == name and r["seed"] == seed)]
            for test_day in days:
                t0 = time.time()
                tr, te = day != test_day, day == test_day
                if family == "linear":
                    P[te] = gp.linear_fit_predict(cont[tr], sgn[tr], Y[tr], cont[te], sgn[te])
                    loss = float("nan")
                elif family == "pi":
                    sc = gp.Scaler().fit(cont[tr], Y[tr])
                    xtr, xte = sc.x(cont[tr], sgn[tr]), sc.x(cont[te], sgn[te])
                    model, loss = train_pi(name, xtr, pin[tr], Y[tr], sc.ys, priors, args.epochs, seed)
                    P[te] = predict_pi(model, xte, pin[te])
                    pi_rows += [{"model": name, "seed": seed, "test_day": test_day, **r}
                                for r in model.params_table(priors[0])]
                    pd.DataFrame(pi_rows).to_csv(pi_path, index=False)
                else:
                    sc = gp.Scaler().fit(cont[tr], Y[tr])
                    xtr, xte = sc.x(cont[tr], sgn[tr]), sc.x(cont[te], sgn[te])
                    ytr = ((Y[tr] - sc.ym) / sc.ys).astype(np.float32)
                    model, loss = train(family, xtr, ytr, args.epochs, seed)
                    P[te] = predict(model, xte) * sc.ys + sc.ym
                dt = time.time() - t0
                log.append({"seed": seed, "model": name, "test_day": test_day, "train_loss": loss, "sec": dt})
                print(f"seed {seed} {name:17s} 測試 {test_day} 訓練損失 {loss:.4f} {dt:6.1f} 秒", flush=True)
            preds[f"{name}__s{seed}"] = P
            np.savez_compressed(out / "preds.npz", **preds)        # 每做完一個模型就存，中斷也不會全丟
            pd.DataFrame(log).to_csv(out / "train_log.csv", index=False)
    print(f"輸出：{out}")


if __name__ == "__main__":
    main()
