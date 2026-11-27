import json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import (roc_auc_score, average_precision_score, roc_curve,
                             precision_recall_curve, precision_score,
                             recall_score, f1_score)

OUT = Path("experiment/02_models"); FIG = Path("experiment/figures")
FIG.mkdir(parents=True, exist_ok=True)
STYLE = {"ChemBERTa + LR":  ("#2b6cb0", "-",   "Transformer (frozen) + LR"),
         "RandomForest":    ("#c05621", "--",  "Morgan FP + RandomForest"),
         "LogisticRegression": ("#2f855a", "-.", "Morgan FP + LogisticRegression")}

series = []
cb = pd.read_csv(OUT / "chemberta_val_predictions.csv")
series.append(("ChemBERTa + LR", cb["y_true"].to_numpy(), cb["prob"].to_numpy()))

b = pd.read_csv(OUT / "baseline_val_predictions.csv")
if "split" in b.columns:
    b = b.loc[b["split"] == "val"]
print("기준선 val 행:", len(b))
for c in b.columns:
    if c.startswith("pred_"):
        series.append((c[5:], b["label"].to_numpy(), b[c].to_numpy()))
print("계열:", [s[0] for s in series])

def row(name, y, s):
    pr, rc, th = precision_recall_curve(y, s)
    f1 = np.divide(2*pr*rc, pr+rc, out=np.zeros_like(pr), where=(pr+rc) > 0)
    cut = float(th[int(np.argmax(f1[:-1]))]) if len(th) else 0.5
    p = (s >= cut).astype(int)
    k = max(1, int(round(len(y)*0.05)))
    top = np.argsort(-s, kind="mergesort")[:k]
    return {"model": name, "n_val": len(y),
            "ROC-AUC": round(float(roc_auc_score(y, s)), 4),
            "PR-AUC": round(float(average_precision_score(y, s)), 4),
            "precision": round(float(precision_score(y, p, zero_division=0)), 3),
            "recall": round(float(recall_score(y, p, zero_division=0)), 3),
            "F1": round(float(f1_score(y, p, zero_division=0)), 3),
            "EF_5pct": round(float(y[top].mean()/y.mean()), 3),
            "threshold": round(cut, 4)}

tab = pd.DataFrame([row(n, y, s) for n, y, s in series]).sort_values(
    "ROC-AUC", ascending=False)
base = float(series[0][1].mean())
tab["PR_AUC_random"] = round(base, 4)
tab["EF_5pct_max"] = round(1.0/base, 3)
tab.to_csv(OUT / "val_comparison_metrics.csv", index=False, encoding="utf-8-sig")
print(); print(tab.to_string(index=False))

fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=200)
for name, y, s in series:
    col, ls, lab = STYLE.get(name, ("#4a5568", ":", name))
    fpr, tpr, _ = roc_curve(y, s)
    ax[0].plot(fpr, tpr, color=col, ls=ls, lw=2,
               label=f"{lab}  AUC={roc_auc_score(y, s):.3f}")
    pr, rc, _ = precision_recall_curve(y, s)
    ax[1].plot(rc, pr, color=col, ls=ls, lw=2,
               label=f"{lab}  AP={average_precision_score(y, s):.3f}")
ax[0].plot([0, 1], [0, 1], color="#9aa5b1", ls=":", lw=1.5, label="random")
ax[1].axhline(base, color="#9aa5b1", ls=":", lw=1.5, label=f"random = {base:.3f}")
ax[0].set(xlabel="False positive rate", ylabel="True positive rate",
          title="ROC (validation, n=%d)" % len(series[0][1]))
ax[1].set(xlabel="Recall", ylabel="Precision", title="Precision-Recall (validation)")
for a in ax:
    a.set(xlim=(0, 1), ylim=(0, 1.02)); a.grid(alpha=0.25, lw=0.6); a.set_axisbelow(True)
    for sp in ("top",

@'
import json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import (roc_auc_score, average_precision_score, roc_curve,
                             precision_recall_curve, precision_score,
                             recall_score, f1_score)

OUT = Path("experiment/02_models"); FIG = Path("experiment/figures")
FIG.mkdir(parents=True, exist_ok=True)
STYLE = {"ChemBERTa + LR":  ("#2b6cb0", "-",   "Transformer (frozen) + LR"),
         "RandomForest":    ("#c05621", "--",  "Morgan FP + RandomForest"),
         "LogisticRegression": ("#2f855a", "-.", "Morgan FP + LogisticRegression")}

series = []
cb = pd.read_csv(OUT / "chemberta_val_predictions.csv")
series.append(("ChemBERTa + LR", cb["y_true"].to_numpy(), cb["prob"].to_numpy()))

b = pd.read_csv(OUT / "baseline_val_predictions.csv")
if "split" in b.columns:
    b = b.loc[b["split"] == "val"]
print("기준선 val 행:", len(b))
for c in b.columns:
    if c.startswith("pred_"):
        series.append((c[5:], b["label"].to_numpy(), b[c].to_numpy()))
print("계열:", [s[0] for s in series])

def row(name, y, s):
    pr, rc, th = precision_recall_curve(y, s)
    f1 = np.divide(2*pr*rc, pr+rc, out=np.zeros_like(pr), where=(pr+rc) > 0)
    cut = float(th[int(np.argmax(f1[:-1]))]) if len(th) else 0.5
    p = (s >= cut).astype(int)
    k = max(1, int(round(len(y)*0.05)))
    top = np.argsort(-s, kind="mergesort")[:k]
    return {"model": name, "n_val": len(y),
            "ROC-AUC": round(float(roc_auc_score(y, s)), 4),
            "PR-AUC": round(float(average_precision_score(y, s)), 4),
            "precision": round(float(precision_score(y, p, zero_division=0)), 3),
            "recall": round(float(recall_score(y, p, zero_division=0)), 3),
            "F1": round(float(f1_score(y, p, zero_division=0)), 3),
            "EF_5pct": round(float(y[top].mean()/y.mean()), 3),
            "threshold": round(cut, 4)}

tab = pd.DataFrame([row(n, y, s) for n, y, s in series]).sort_values(
    "ROC-AUC", ascending=False)
base = float(series[0][1].mean())
tab["PR_AUC_random"] = round(base, 4)
tab["EF_5pct_max"] = round(1.0/base, 3)
tab.to_csv(OUT / "val_comparison_metrics.csv", index=False, encoding="utf-8-sig")
print(); print(tab.to_string(index=False))

fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=200)
for name, y, s in series:
    col, ls, lab = STYLE.get(name, ("#4a5568", ":", name))
    fpr, tpr, _ = roc_curve(y, s)
    ax[0].plot(fpr, tpr, color=col, ls=ls, lw=2,
               label=f"{lab}  AUC={roc_auc_score(y, s):.3f}")
    pr, rc, _ = precision_recall_curve(y, s)
    ax[1].plot(rc, pr, color=col, ls=ls, lw=2,
               label=f"{lab}  AP={average_precision_score(y, s):.3f}")
ax[0].plot([0, 1], [0, 1], color="#9aa5b1", ls=":", lw=1.5, label="random")
ax[1].axhline(base, color="#9aa5b1", ls=":", lw=1.5, label=f"random = {base:.3f}")
ax[0].set(xlabel="False positive rate", ylabel="True positive rate",
          title="ROC (validation, n=%d)" % len(series[0][1]))
ax[1].set(xlabel="Recall", ylabel="Precision", title="Precision-Recall (validation)")
for a in ax:
    a.set(xlim=(0, 1), ylim=(0, 1.02)); a.grid(alpha=0.25, lw=0.6); a.set_axisbelow(True)
    for sp in ("top", "right"): a.spines[sp].set_visible(False)
    a.legend(frameon=False, fontsize=8, loc="lower left" if a is ax[1] else "lower right")
fig.tight_layout(); fig.savefig(FIG / "fig04_val_model_comparison.png", bbox_inches="tight")
print("\n저장:", FIG / "fig04_val_model_comparison.png")

snap = Path.home()/".cache/huggingface/hub/models--DeepChem--ChemBERTa-77M-MLM/snapshots"
hashes = [p.name for p in snap.iterdir()] if snap.exists() else []
mp = OUT / "chemberta_metadata.json"
if mp.exists():
    d = json.loads(mp.read_text(encoding="utf-8"))
    d["cached_snapshots"] = hashes
    d["pooler_note"] = ("pooler.dense가 체크포인트에 없어 무작위 초기화되지만, "
                        "코드가 last_hidden_state 평균 풀링만 사용하므로 결과에 영향 없음")
    mp.write_text(json.dumps(d, ensure_ascii=False, indent=2), encoding="utf-8")
    print("캐시 스냅샷 해시:", hashes)
