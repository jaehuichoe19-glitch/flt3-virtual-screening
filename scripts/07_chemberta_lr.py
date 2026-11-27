import json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import torch
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from transformers import AutoTokenizer, AutoModel
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (roc_auc_score, average_precision_score,
                             precision_recall_curve, roc_curve,
                             precision_score, recall_score, f1_score)

MODEL_ID  = "DeepChem/ChemBERTa-77M-MLM"
REVISION  = "ed8a5374f2024ec8da53760af91a33fb8f6a15ff"
SPLIT_CSV = Path("experiment/01_chembl/flt3_split.csv")
BASE_PRED = Path("experiment/02_models/baseline_val_predictions.csv")
OUT_DIR   = Path("experiment/02_models")
FIG_DIR   = Path("experiment/figures")
SEED, BATCH, MAXLEN = 42, 64, 256

C_BERT, C_RF, C_LR, C_REF = "#2b6cb0", "#c05621", "#2f855a", "#9aa5b1"

OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

print("=== 0) 입력 파일 열 확인 ===", flush=True)
if not SPLIT_CSV.exists():
    print("없음:", SPLIT_CSV); sys.exit(1)
df = pd.read_csv(SPLIT_CSV)
print("행:", f"{len(df):,}", "/ 열:", list(df.columns))

def pick(cands, kind):
    for c in cands:
        if c in df.columns:
            print(f"  {kind:8s} -> '{c}'")
            return c
    print(f"  {kind} 열을 못 찾음. 후보 {cands} / 실제 {list(df.columns)}")
    sys.exit(1)

col_smi = pick(["smiles","canonical_smiles","SMILES"], "smiles")
col_y   = pick(["label","active","is_active","y"], "label")
col_sp  = pick(["split","set","subset"], "split")
col_id  = pick(["chembl_id","molecule_chembl_id","id"], "id")

df[col_y] = pd.to_numeric(df[col_y], errors="coerce").astype("Int64")
if df[col_y].isna().any():
    print("라벨에 결측/비수치:", int(df[col_y].isna().sum())); sys.exit(1)
df[col_y] = df[col_y].astype(int)
print("split 값:", df[col_sp].value_counts().to_dict())
print("라벨 값:", df[col_y].value_counts().to_dict())

print()
print("=== 1) ChemBERTa 임베딩 (학습 없음) ===", flush=True)
dev = "cuda" if torch.cuda.is_available() else "cpu"
print("장치:", dev)
tok = AutoTokenizer.from_pretrained(MODEL_ID, revision=REVISION)
mdl = AutoModel.from_pretrained(MODEL_ID, revision=REVISION).to(dev).eval()
resolved = getattr(mdl.config, "_commit_hash", None)
print("모델:", MODEL_ID, "/ revision:", REVISION, "/ 확인된 커밋:", resolved)
print("파라미터 수:", f"{sum(p.numel() for p in mdl.parameters()):,}")

smis = df[col_smi].astype(str).tolist()
t0 = time.time()
embs = []
with torch.no_grad():
    for i in range(0, len(smis), BATCH):
        enc = tok(smis[i:i+BATCH], padding=True, truncation=True,
                  max_length=MAXLEN, return_tensors="pt").to(dev)
        h = mdl(**enc).last_hidden_state
        m = enc["attention_mask"].unsqueeze(-1).to(h.dtype)
        embs.append(((h * m).sum(1) / m.sum(1).clamp(min=1e-9)).cpu().numpy())
        if (i // BATCH) % 20 == 0:
            print(f"  {min(i+BATCH, len(smis)):,}/{len(smis):,}", flush=True)
X = np.vstack(embs).astype(np.float32)
print(f"임베딩 {X.shape} / {time.time()-t0:.1f}초  (평균 풀링, attention mask 반영)")

m_tr = (df[col_sp] == "train").to_numpy()
m_va = (df[col_sp] == "val").to_numpy()
m_te = (df[col_sp] == "test").to_numpy()
y = df[col_y].to_numpy()
print("train/val/test:", m_tr.sum(), m_va.sum(), m_te.sum())

np.savez_compressed(OUT_DIR / "chemberta_embeddings.npz",
                    X=X, y=y, split=df[col_sp].astype(str).to_numpy(),
                    chembl_id=df[col_id].astype(str).to_numpy())

print()
print("=== 2) 경량 분류기 (train에서만 fit) ===", flush=True)
sc = StandardScaler().fit(X[m_tr])
clf = LogisticRegression(max_iter=5000, random_state=SEED).fit(sc.transform(X[m_tr]), y[m_tr])
p_va = clf.predict_proba(sc.transform(X[m_va]))[:, 1]
y_va = y[m_va]

prec, rec, thr = precision_recall_curve(y_va, p_va)
f1s = np.divide(2*prec*rec, prec+rec, out=np.zeros_like(prec), where=(prec+rec) > 0)
best = int(np.argmax(f1s[:-1])) if len(thr) else 0
cut = float(thr[best]) if len(thr) else 0.5
pred = (p_va >= cut).astype(int)

def ef(yv, s, frac=0.05):
    k = max(1, int(round(len(yv)*frac)))
    top = np.argsort(-s, kind="mergesort")[:k]
    return float(yv[top].mean() / yv.mean())

met = {
    "model": "ChemBERTa-77M-MLM (frozen) + LogisticRegression",
    "ROC-AUC":   round(float(roc_auc_score(y_va, p_va)), 4),
    "PR-AUC":    round(float(average_precision_score(y_va, p_va)), 4),
    "precision": round(float(precision_score(y_va, pred, zero_division=0)), 3),
    "recall":    round(float(recall_score(y_va, pred, zero_division=0)), 3),
    "F1":        round(float(f1_score(y_va, pred, zero_division=0)), 3),
    "EF_5pct":   round(ef(y_va, p_va), 3),
    "threshold": round(cut, 4),
    "PR_AUC_random_baseline": round(float(y_va.mean()), 4),
}
for k, v in met.items():
    print(f"  {k:24s} {v}")
pd.DataFrame([met]).to_csv(OUT_DIR / "chemberta_metrics.csv",
                           index=False, encoding="utf-8-sig")
pd.DataFrame({"chembl_id": df.loc[m_va, col_id].astype(str).to_numpy(),
              "y_true": y_va, "prob": p_va, "pred": pred}).to_csv(
    OUT_DIR / "chemberta_val_predictions.csv", index=False, encoding="utf-8-sig")

print()
print("=== 3) 기준선과 비교 그림 ===", flush=True)
overlay = {}
if BASE_PRED.exists():
    b = pd.read_csv(BASE_PRED)
    print("기준선 파일 열:", list(b.columns))
    ycol = next((c for c in ["y_true","label","active","y"] if c in b.columns), None)
    if ycol and "model" in b.columns:
        pcol = next((c for c in b.columns
                     if any(t in c.lower() for t in ("prob","score","pred"))), None)
        if pcol:
            for name, g in b.groupby("model"):
                overlay[str(name)] = (g[ycol].to_numpy(), g[pcol].to_numpy())
    elif ycol:
        for c in b.columns:
            lc = c.lower()
            if any(t in lc for t in ("prob","score")) and c != ycol:
                overlay[c] = (b[ycol].to_numpy(), b[c].to_numpy())
    print("겹칠 기준선:", list(overlay) if overlay else "자동 인식 실패 (ChemBERTa만 그림)")
else:
    print("기준선 파일 없음 (ChemBERTa만 그림)")

style = {"rf": (C_RF, "--", "o"), "random": (C_LR, "-.", "s")}
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=200)
plt.rcParams["axes.unicode_minus"] = False

series = [("ChemBERTa + LR", y_va, p_va, C_BERT, "-", "^")]
for i, (nm, (yy, ss)) in enumerate(overlay.items()):
    key = "rf" if "rf" in nm.lower() or "forest" in nm.lower() else "random"
    c, ls, mk = style[key] if i == 0 else (C_LR, "-.", "s")
    series.append((nm, np.asarray(yy), np.asarray(ss), c, ls, mk))

for nm, yy, ss, c, ls, mk in series:
    fpr, tpr, _ = roc_curve(yy, ss)
    ax[0].plot(fpr, tpr, color=c, ls=ls, lw=2,
               label=f"{nm}  AUC={roc_auc_score(yy, ss):.3f}")
    pr, rc, _ = precision_recall_curve(yy, ss)
    ax[1].plot(rc, pr, color=c, ls=ls, lw=2,
               label=f"{nm}  AP={average_precision_score(yy, ss):.3f}")

ax[0].plot([0, 1], [0, 1], color=C_REF, ls=":", lw=1.5, label="random")
ax[1].axhline(y_va.mean(), color=C_REF, ls=":", lw=1.5,
              label=f"random = {y_va.mean():.3f}")
ax[0].set(xlabel="False positive rate", ylabel="True positive rate",
          title="ROC (validation)", xlim=(0, 1), ylim=(0, 1.02))
ax[1].set(xlabel="Recall", ylabel="Precision",
          title="Precision-Recall (validation)", xlim=(0, 1), ylim=(0, 1.02))
for a in ax:
    a.grid(alpha=0.25, lw=0.6)
    a.set_axisbelow(True)
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)
    a.legend(frameon=False, fontsize=8, loc="lower left" if a is ax[1] else "lower right")
fig.tight_layout()
fig.savefig(FIG_DIR / "fig04_chemberta_val.png", bbox_inches="tight")
print("저장:", FIG_DIR / "fig04_chemberta_val.png")

import sklearn, transformers
(OUT_DIR / "chemberta_metadata.json").write_text(json.dumps({
    "model_id": MODEL_ID, "revision": REVISION, "resolved_commit": resolved,
    "pooling": "mean over tokens with attention mask",
    "frozen": True, "trainable_head": "LogisticRegression(max_iter=5000)",
    "scaler": "StandardScaler fit on train only",
    "threshold_rule": "val F1 maximum",
    "seed": SEED, "batch": BATCH, "max_length": MAXLEN,
    "embedding_dim": int(X.shape[1]), "device": dev,
    "n_train": int(m_tr.sum()), "n_val": int(m_va.sum()), "n_test": int(m_te.sum()),
    "test_used": False,
    "versions": {"torch": torch.__version__, "transformers": transformers.__version__,
                 "sklearn": sklearn.__version__, "pandas": pd.__version__},
    "metrics_val": met,
}, ensure_ascii=False, indent=2), encoding="utf-8")

print()
print("test 세트는 열지 않았습니다 (n=%d). 2단계-D에서 1회만 사용." % m_te.sum())
