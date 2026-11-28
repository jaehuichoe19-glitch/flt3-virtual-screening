"""fig06: test 세트 최종 비교 (ROC, PR, val->test 변화).

- 색은 색약 안전성 검사를 통과한 4색 고정 순서로 배정한다.
- 3단: (1) test ROC, (2) test PR, (3) PR-AUC를 무작위 기준으로 나눈 val->test 변화.
- 3단을 넣는 이유: test는 active 비율이 0.6212로 val(0.5624)보다 높아 PR-AUC가
  그냥 커 보인다. 무작위 기준으로 나누면 실제 변화가 드러나고, 선이 교차하지
  않는 것으로 모델 순위가 유지됐음을 한 눈에 보여줄 수 있다.
- 범례는 곡선을 가리지 않는 빈 영역에 두고, 3단 라벨은 겹치면 자동으로 벌린다.
- 축/범례는 영문. matplotlib 기본 폰트에 한글 글리프가 없다.

출력: experiment/figures/fig06_final_test.png
      experiment/02_models/final_test_normalized.csv
"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import (roc_curve, precision_recall_curve,
                             roc_auc_score, average_precision_score)

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "experiment", "02_models")
FIG = os.path.join(ROOT, "experiment", "figures")
os.makedirs(FIG, exist_ok=True)

PALETTE = {"Morgan+RF": "#0173B2", "Morgan+LR": "#DE8F05",
           "ChemBERTa+LR": "#029E73", "Chemprop GNN": "#CC78BC"}
ORDER = ["Morgan+RF", "Morgan+LR", "ChemBERTa+LR", "Chemprop GNN"]
LONG = {"Morgan+RF": "Morgan+RandomForest",
        "Morgan+LR": "Morgan+LogisticRegression",
        "ChemBERTa+LR": "ChemBERTa+LogisticRegression",
        "Chemprop GNN": "Chemprop GNN (default)"}

split_df = pd.read_csv(os.path.join(ROOT, "experiment", "01_chembl",
                                    "flt3_split.csv"))
truth = split_df[["canonical_smiles", "label"]].rename(
    columns={"label": "y_true"})

preds = {}

mg = pd.read_csv(os.path.join(OUT, "final_test_predictions_morgan.csv"))
preds["Morgan+RF"] = (mg["label"].to_numpy(),
                      mg["pred_Morgan+RandomForest"].to_numpy(float))
preds["Morgan+LR"] = (mg["label"].to_numpy(),
                      mg["pred_Morgan+LogisticRegression"].to_numpy(float))

cb = pd.read_csv(os.path.join(OUT, "final_test_predictions_chemberta.csv"))
preds["ChemBERTa+LR"] = (cb["label"].to_numpy(), cb["pred"].to_numpy(float))

cp = pd.read_csv(os.path.join(OUT, "chemprop_run", "model_0",
                              "test_predictions.csv"))
cpm = cp.merge(truth, left_on="smiles", right_on="canonical_smiles",
               how="inner")
preds["Chemprop GNN"] = (cpm["y_true"].to_numpy(),
                         cpm["label"].to_numpy(float))

for k, (y, p) in preds.items():
    print(f"{k}: n={len(y)} ROC={roc_auc_score(y,p):.4f} "
          f"PR={average_precision_score(y,p):.4f}")

base = float(preds["Morgan+RF"][0].mean())

met = pd.read_csv(os.path.join(OUT, "final_test_metrics_all.csv"))
rows = []
for short in ORDER:
    sub = met[met["model"] == LONG[short]]
    r = {"model": short}
    for sp in ["val", "test"]:
        s = sub[sub["split"] == sp].iloc[0]
        r[f"PR_AUC_{sp}"] = float(s["PR_AUC"])
        r[f"PR_AUC_over_random_{sp}"] = round(
            float(s["PR_AUC"]) / float(s["PR_AUC_random"]), 4)
    rows.append(r)
norm = pd.DataFrame(rows)
norm.to_csv(os.path.join(OUT, "final_test_normalized.csv"), index=False)

fig, ax = plt.subplots(1, 3, figsize=(14.0, 4.2))

for short in ORDER:
    y, p = preds[short]
    c = PALETTE[short]
    fpr, tpr, _ = roc_curve(y, p)
    ax[0].plot(fpr, tpr, lw=2.0, color=c,
               label=f"{short} ({roc_auc_score(y,p):.3f})")
    prec, rec, _ = precision_recall_curve(y, p)
    ax[1].plot(rec, prec, lw=2.0, color=c,
               label=f"{short} ({average_precision_score(y,p):.3f})")

ax[0].plot([0, 1], [0, 1], ls="--", lw=1.0, color="#9a9a9a", label="random")
ax[0].set_xlabel("False positive rate"); ax[0].set_ylabel("True positive rate")
ax[0].set_ylim(-0.02, 1.02)
ax[0].set_title("ROC on test set (AUC)", fontsize=10)
ax[0].legend(fontsize=7.5, loc="lower right", frameon=False)

ax[1].axhline(base, ls="--", lw=1.0, color="#9a9a9a",
              label=f"random = {base:.3f}")
ax[1].set_xlabel("Recall"); ax[1].set_ylabel("Precision")
ax[1].set_ylim(0.35, 1.03)
ax[1].set_title("Precision-Recall on test set (AP)", fontsize=10)
ax[1].legend(fontsize=7.5, loc="lower right", frameon=False)

# 3단: 라벨이 겹치지 않도록 최소 간격을 강제하고 연결선을 그린다
xs = [0, 1]
pts = sorted(((float(norm.loc[norm["model"] == s,
                              "PR_AUC_over_random_test"].iloc[0]), s)
              for s in ORDER), reverse=True)
span = pts[0][0] - pts[-1][0]
gap = max(0.045, span * 0.14)
lab_y = []
for i, (v, s) in enumerate(pts):
    lab_y.append(v if i == 0 else min(v, lab_y[-1] - gap))

for short in ORDER:
    r = norm[norm["model"] == short].iloc[0]
    ys = [r["PR_AUC_over_random_val"], r["PR_AUC_over_random_test"]]
    ax[2].plot(xs, ys, lw=2.0, marker="o", ms=8, color=PALETTE[short])

for (v, s), ly in zip(pts, lab_y):
    c = PALETTE[s]
    ax[2].plot([1.03, 1.13], [v, ly], lw=0.8, color=c, clip_on=False)
    ax[2].text(1.16, ly, s, fontsize=8.5, va="center", color=c)

ax[2].axhline(1.0, ls="--", lw=1.0, color="#9a9a9a")
ax[2].text(-0.08, 1.008, "random = 1.0", fontsize=7.5, color="#6a6a6a")
ax[2].set_xticks(xs); ax[2].set_xticklabels(["validation", "test"])
ax[2].set_xlim(-0.12, 2.05)
ax[2].set_ylim(0.97, max(v for v, _ in pts) + 0.22)
ax[2].set_ylabel("PR-AUC / random baseline")
ax[2].set_title("Ranking is preserved from val to test", fontsize=10)

for a in ax:
    a.grid(alpha=0.22, lw=0.6)
    a.set_axisbelow(True)
    for side in ["top", "right"]:
        a.spines[side].set_visible(False)

fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig06_final_test.png"), dpi=200)
print()
print(norm.to_string(index=False))