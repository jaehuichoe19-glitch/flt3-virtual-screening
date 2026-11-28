"""2단계-D (나머지): ChemBERTa, Chemprop의 test 성능을 더해 4종 최종 비교표를 만든다.

원칙
- 정답 라벨은 예측 CSV에서 읽지 않고 항상 flt3_split.csv에서 가져온다.
  (chemprop의 best.pt 예측은 입력의 label 열을 예측값으로 덮어쓰기 때문)
- 예측 확률 열은 [0,1] 범위 검사로 자동 선택한다.
- 임계값은 각 모델의 val에서 F1 최대 지점으로 정하고 test에 그대로 적용한다.
- 모든 지표는 sklearn으로 재계산한다. 도구 내부 로그 수치는 쓰지 않는다.

출력: experiment/02_models/final_test_metrics_all.csv
      experiment/02_models/final_test_predictions_chemberta.csv
"""
import os
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import (roc_auc_score, average_precision_score,
                             precision_recall_curve, precision_score,
                             recall_score, f1_score)

ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "experiment", "02_models")
SEED = 42

split_df = pd.read_csv(os.path.join(ROOT, "experiment", "01_chembl", "flt3_split.csv"))
truth_by_smiles = split_df[["canonical_smiles", "label"]].rename(
    columns={"label": "y_true"})


def ef(y, score, frac=0.05):
    n = max(1, int(round(len(y) * frac)))
    top = np.argsort(-score)[:n]
    return float(y[top].mean() / y.mean())


def val_threshold(y, p):
    prec, rec, thr = precision_recall_curve(y, p)
    f1 = np.divide(2 * prec * rec, prec + rec,
                   out=np.zeros_like(prec), where=(prec + rec) > 0)
    return 0.5 if len(thr) == 0 else float(thr[int(np.nanargmax(f1[:-1]))])


def report(name, split, y, p, t):
    yhat = (p >= t).astype(int)
    return {"model": name, "split": split, "n": int(len(y)),
            "active_ratio": round(float(y.mean()), 4),
            "ROC_AUC": round(roc_auc_score(y, p), 4),
            "PR_AUC": round(average_precision_score(y, p), 4),
            "PR_AUC_random": round(float(y.mean()), 4),
            "EF_5pct": round(ef(y, p, 0.05), 3),
            "EF_max_possible": round(1 / float(y.mean()), 3),
            "threshold": round(t, 4),
            "precision": round(precision_score(y, yhat, zero_division=0), 4),
            "recall": round(recall_score(y, yhat, zero_division=0), 4),
            "F1": round(f1_score(y, yhat, zero_division=0), 4)}


def load_pred(path):
    """예측 CSV에서 (정답, 예측확률)을 뽑는다. 정답은 split 파일 기준."""
    d = pd.read_csv(path)
    scol = next(c for c in d.columns if "smiles" in c.lower())
    m = d.merge(truth_by_smiles, left_on=scol,
                right_on="canonical_smiles", how="inner")
    if len(m) == 0:
        raise SystemExit(f"{path}: SMILES가 split 파일과 하나도 맞지 않음")
    y = m["y_true"].to_numpy()
    picked = None
    for c in d.columns:
        if c == scol:
            continue
        v = pd.to_numeric(m[c], errors="coerce")
        if v.isna().any():
            continue
        a = v.to_numpy(dtype=float)
        if a.min() < 0.0 or a.max() > 1.0:
            continue
        if set(np.unique(a)).issubset({0.0, 1.0}):
            continue          # 0/1만 있으면 정답 열이므로 제외
        picked = c
        break
    if picked is None:
        raise SystemExit(f"{path}: 확률 열을 찾지 못함. 열 = {list(d.columns)}")
    print(f"  {os.path.basename(path)}: n={len(m)} 확률열='{picked}' "
          f"범위 {a.min():.4f}~{a.max():.4f}")
    return y, m[picked].to_numpy(dtype=float)


rows = []

# 1) Morgan 두 모델 — 10번 스크립트 결과를 그대로 가져온다
morgan = pd.read_csv(os.path.join(OUT, "final_test_metrics_morgan.csv"))
rows.extend(morgan.to_dict("records"))

# 2) ChemBERTa (frozen) + LogisticRegression
print("ChemBERTa:")
z = np.load(os.path.join(OUT, "chemberta_embeddings.npz"), allow_pickle=True)
X, y_all, sp = z["X"], z["y"], z["split"].astype(str)
ids = z["chembl_id"].astype(str)
sc = StandardScaler().fit(X[sp == "train"])
clf = LogisticRegression(max_iter=3000, C=1.0, random_state=SEED)
clf.fit(sc.transform(X[sp == "train"]), y_all[sp == "train"])
pva = clf.predict_proba(sc.transform(X[sp == "val"]))[:, 1]
pte = clf.predict_proba(sc.transform(X[sp == "test"]))[:, 1]
t = val_threshold(y_all[sp == "val"], pva)
print(f"  threshold(val) = {t:.4f}")
rows.append(report("ChemBERTa+LogisticRegression", "val", y_all[sp == "val"], pva, t))
rows.append(report("ChemBERTa+LogisticRegression", "test", y_all[sp == "test"], pte, t))
pd.DataFrame({"chembl_id": ids[sp == "test"], "label": y_all[sp == "test"],
              "pred": pte}).to_csv(
    os.path.join(OUT, "final_test_predictions_chemberta.csv"), index=False)

# 3) Chemprop GNN (기본 설정 run1)
print("Chemprop run1:")
_cv = pd.read_csv(os.path.join(OUT, "chemprop_val_predictions.csv"))
yv, pv = _cv["y_true"].to_numpy(), _cv["prob"].to_numpy(dtype=float)
print(f"  chemprop_val_predictions.csv: n={len(yv)} prob {pv.min():.4f}~{pv.max():.4f}")
yt, pt = load_pred(os.path.join(OUT, "chemprop_run", "model_0",
                                "test_predictions.csv"))
tc = val_threshold(yv, pv)
print(f"  threshold(val) = {tc:.4f}")
rows.append(report("Chemprop GNN (default)", "val", yv, pv, tc))
rows.append(report("Chemprop GNN (default)", "test", yt, pt, tc))

met = pd.DataFrame(rows)
met.to_csv(os.path.join(OUT, "final_test_metrics_all.csv"), index=False)
print()
print(met.to_string(index=False))