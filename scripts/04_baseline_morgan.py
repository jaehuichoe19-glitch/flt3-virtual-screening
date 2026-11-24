"""2단계-A — baseline: Morgan fingerprint + LogisticRegression / RandomForest.

GPU 불필요, CPU로 1~2분. 이후 ChemBERTa·Chemprop과 같은 split에서 비교한다.
평가는 **val에서만** 한다. test는 2단계 마지막에 한 번만 연다 (교안 W09).

입력:  experiment/01_chembl/flt3_split.csv
출력:  experiment/02_models/baseline_metrics.csv
       experiment/02_models/baseline_val_predictions.csv
       experiment/figures/fig03_baseline_val.png
"""
import os, json
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (roc_auc_score, average_precision_score,
                             precision_recall_curve, roc_curve,
                             precision_score, recall_score)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "experiment", "02_models")
FIG = os.path.join(ROOT, "experiment", "figures")
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)
SEED, RADIUS, NBITS = 42, 2, 2048

df = pd.read_csv(os.path.join(ROOT, "experiment", "01_chembl", "flt3_split.csv"))
gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=NBITS)

def featurize(smiles):
    X, keep = [], []
    for i, s in enumerate(smiles):
        m = Chem.MolFromSmiles(s)
        if m is None:
            keep.append(False); continue
        X.append(np.asarray(gen.GetFingerprintAsNumPy(m), dtype=np.uint8))
        keep.append(True)
    return np.vstack(X), np.asarray(keep)

sets = {}
for sp in ["train", "val", "test"]:
    d = df[df["split"] == sp].reset_index(drop=True)
    X, keep = featurize(d["canonical_smiles"])
    sets[sp] = (X, d.loc[keep, "label"].to_numpy(), d.loc[keep].reset_index(drop=True))
    print(f"{sp}: {X.shape[0]} molecules, {X.shape[1]} bits, active {d.loc[keep,'label'].mean():.3f}")

Xtr, ytr, _ = sets["train"]
Xva, yva, dva = sets["val"]

def ef(y, score, frac=0.05):
    """Enrichment Factor @ frac — 상위 frac 안의 active 밀도 / 전체 active 비율."""
    n = max(1, int(round(len(y) * frac)))
    top = np.argsort(-score)[:n]
    return float((y[top].mean()) / y.mean())

models = {
    "LogisticRegression": LogisticRegression(max_iter=3000, C=1.0,
                                             random_state=SEED),
    "RandomForest": RandomForestClassifier(n_estimators=500, min_samples_leaf=2,
                                           random_state=SEED, n_jobs=-1),
}

rows, curves = [], {}
for name, clf in models.items():
    clf.fit(Xtr, ytr)
    p = clf.predict_proba(Xva)[:, 1]
    # 임계값은 val에서 F1 최대가 되는 지점으로 선택 (test는 건드리지 않음)
    prec, rec, thr = precision_recall_curve(yva, p)
    f1 = np.divide(2 * prec * rec, prec + rec,
                   out=np.zeros_like(prec), where=(prec + rec) > 0)
    best = int(np.nanargmax(f1[:-1])) if len(thr) else 0
    t = float(thr[best]) if len(thr) else 0.5
    yhat = (p >= t).astype(int)
    rows.append({
        "model": name, "split": "val", "n": len(yva),
        "ROC_AUC": round(roc_auc_score(yva, p), 4),
        "PR_AUC": round(average_precision_score(yva, p), 4),
        "PR_AUC_random_baseline": round(float(yva.mean()), 4),
        "EF_5pct": round(ef(yva, p, 0.05), 3),
        "EF_max_possible": round(1 / yva.mean(), 3),
        "threshold_from_val": round(t, 4),
        "precision_at_thr": round(precision_score(yva, yhat), 4),
        "recall_at_thr": round(recall_score(yva, yhat), 4),
    })
    curves[name] = (p, prec, rec)
    dva[f"pred_{name}"] = p

met = pd.DataFrame(rows)
met.to_csv(os.path.join(OUT, "baseline_metrics.csv"), index=False)
dva.to_csv(os.path.join(OUT, "baseline_val_predictions.csv"), index=False)

fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
for name, (p, prec, rec) in curves.items():
    fpr, tpr, _ = roc_curve(yva, p)
    ax[0].plot(fpr, tpr, lw=1.8,
               label=f"{name} (AUC {roc_auc_score(yva,p):.3f})")
    ax[1].plot(rec, prec, lw=1.8,
               label=f"{name} (AP {average_precision_score(yva,p):.3f})")
ax[0].plot([0, 1], [0, 1], "k--", lw=1, label="random")
ax[0].set_xlabel("FPR"); ax[0].set_ylabel("TPR"); ax[0].set_title("ROC (val)")
ax[1].axhline(yva.mean(), color="k", ls="--", lw=1,
              label=f"random = {yva.mean():.3f}")
ax[1].set_xlabel("Recall"); ax[1].set_ylabel("Precision")
ax[1].set_title("Precision-Recall (val)")
for a in ax[:2]: a.legend(fontsize=7, loc="lower left")
b = ax[2].bar(met["model"], met["EF_5pct"], color=["#4C72B0", "#55A868"])
ax[2].axhline(1.0, color="k", ls="--", lw=1, label="random = 1.0")
ax[2].axhline(rows[0]["EF_max_possible"], color="#C44E52", ls=":", lw=1.2,
              label=f"max = {rows[0]['EF_max_possible']:.2f}")
ax[2].bar_label(b, fmt="%.2f", fontsize=9)
ax[2].set_ylabel("EF 5%"); ax[2].set_title("Enrichment Factor @5% (val)")
ax[2].legend(fontsize=7); ax[2].tick_params(axis="x", labelsize=8)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig03_baseline_val.png"), dpi=200)

with open(os.path.join(OUT, "baseline_metadata.json"), "w", encoding="utf-8") as f:
    json.dump({"fingerprint": f"Morgan radius={RADIUS}, nBits={NBITS}",
               "seed": SEED, "evaluated_on": "val only (test untouched)",
               "threshold_rule": "val F1 maximum",
               "models": list(models)}, f, ensure_ascii=False, indent=2)
print(); print(met.to_string(index=False))
