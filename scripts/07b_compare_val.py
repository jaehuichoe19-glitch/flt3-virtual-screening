# -*- coding: utf-8 -*-
"""2단계 모델 비교 — val 기준 지표표 + ROC/PR 그림.
Chemprop 추가 후에도 그대로 재실행 가능 (pred_* 열을 자동 인식)."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import (roc_auc_score, average_precision_score, roc_curve,
                             precision_recall_curve, precision_score,
                             recall_score, f1_score)

OUT = Path("experiment/02_models")
FIG = Path("experiment/figures")
FIG.mkdir(parents=True, exist_ok=True)

# 검증 통과 팔레트 + 선 모양(인쇄/색각 대비용 2차 부호화)
STYLE = {
    "ChemBERTa + LR":     ("#2b6cb0", "-",  "Transformer (frozen) + LR"),
    "RandomForest":       ("#c05621", "--", "Morgan FP + RandomForest"),
    "LogisticRegression": ("#2f855a", "-.", "Morgan FP + LogisticRegression"),
    "Chemprop":           ("#6b46c1", (0, (3, 1, 1, 1)), "Chemprop GNN"),
}

series = []

cb_path = OUT / "chemberta_val_predictions.csv"
if cb_path.exists():
    cb = pd.read_csv(cb_path)
    series.append(("ChemBERTa + LR", cb["y_true"].to_numpy(), cb["prob"].to_numpy()))

bl_path = OUT / "baseline_val_predictions.csv"
if bl_path.exists():
    b = pd.read_csv(bl_path)
    if "split" in b.columns:
        b = b.loc[b["split"] == "val"]
    print("기준선 val 행:", len(b))
    for c in b.columns:
        if c.startswith("pred_"):
            series.append((c[5:], b["label"].to_numpy(), b[c].to_numpy()))

cp_path = OUT / "chemprop_val_predictions.csv"
if cp_path.exists():
    cp = pd.read_csv(cp_path)
    series.append(("Chemprop", cp["y_true"].to_numpy(), cp["prob"].to_numpy()))

if not series:
    raise SystemExit("예측 파일이 없습니다. 2단계 스크립트를 먼저 실행하세요.")
print("계열:", [s[0] for s in series])


def metrics_row(name, y, s):
    y = np.asarray(y)
    s = np.asarray(s, dtype=float)
    prec, rec, thr = precision_recall_curve(y, s)
    f1 = np.divide(2 * prec * rec, prec + rec,
                   out=np.zeros_like(prec), where=(prec + rec) > 0)
    cut = float(thr[int(np.argmax(f1[:-1]))]) if len(thr) else 0.5
    pred = (s >= cut).astype(int)
    k = max(1, int(round(len(y) * 0.05)))
    top = np.argsort(-s, kind="mergesort")[:k]
    return {
        "model": name,
        "n_val": int(len(y)),
        "ROC-AUC": round(float(roc_auc_score(y, s)), 4),
        "PR-AUC": round(float(average_precision_score(y, s)), 4),
        "precision": round(float(precision_score(y, pred, zero_division=0)), 3),
        "recall": round(float(recall_score(y, pred, zero_division=0)), 3),
        "F1": round(float(f1_score(y, pred, zero_division=0)), 3),
        "EF_5pct": round(float(y[top].mean() / y.mean()), 3),
        "threshold": round(cut, 4),
    }


table = pd.DataFrame([metrics_row(*x) for x in series]).sort_values(
    "ROC-AUC", ascending=False)
base = float(np.asarray(series[0][1]).mean())
table["PR_AUC_random"] = round(base, 4)
table["EF_5pct_max"] = round(1.0 / base, 3)
table.to_csv(OUT / "val_comparison_metrics.csv", index=False, encoding="utf-8-sig")
print()
print(table.to_string(index=False))

fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=200)
for name, y, s in series:
    color, ls, label = STYLE.get(name, ("#4a5568", ":", name))
    fpr, tpr, _ = roc_curve(y, s)
    ax[0].plot(fpr, tpr, color=color, ls=ls, lw=2,
               label="%s  AUC=%.3f" % (label, roc_auc_score(y, s)))
    prec, rec, _ = precision_recall_curve(y, s)
    ax[1].plot(rec, prec, color=color, ls=ls, lw=2,
               label="%s  AP=%.3f" % (label, average_precision_score(y, s)))

ax[0].plot([0, 1], [0, 1], color="#9aa5b1", ls=":", lw=1.5, label="random")
ax[1].axhline(base, color="#9aa5b1", ls=":", lw=1.5,
              label="random = %.3f" % base)
ax[0].set(xlabel="False positive rate", ylabel="True positive rate",
          title="ROC (validation, n=%d)" % len(series[0][1]))
ax[1].set(xlabel="Recall", ylabel="Precision",
          title="Precision-Recall (validation)")
for a in ax:
    a.set(xlim=(0, 1), ylim=(0, 1.02))
    a.grid(alpha=0.25, lw=0.6)
    a.set_axisbelow(True)
    a.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)
    a.legend(frameon=False, fontsize=8, loc="lower left")
fig.tight_layout()
fig.savefig(FIG / "fig04_val_model_comparison.png", bbox_inches="tight")
print()
print("저장:", FIG / "fig04_val_model_comparison.png")

snap = (Path.home() / ".cache/huggingface/hub"
        / "models--DeepChem--ChemBERTa-77M-MLM" / "snapshots")
hashes = sorted(p.name for p in snap.iterdir()) if snap.exists() else []
meta = OUT / "chemberta_metadata.json"
if meta.exists():
    d = json.loads(meta.read_text(encoding="utf-8"))
    d["cached_snapshots"] = hashes
    d["pooler_note"] = ("pooler.dense가 체크포인트에 없어 무작위 초기화되지만, "
                        "코드가 last_hidden_state 평균 풀링만 사용하므로 결과에 영향 없음")
    meta.write_text(json.dumps(d, ensure_ascii=False, indent=2), encoding="utf-8")
    print("캐시 스냅샷 해시:", hashes)
