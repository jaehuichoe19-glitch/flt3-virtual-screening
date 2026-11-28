"""2단계-D (Morgan 부분): test 세트를 한 번만 열어 최종 성능을 기록한다.

- 임계값은 val의 F1 최대 지점에서 선택하고, test에는 그 값을 그대로 적용한다.
- 학습은 train만 사용한다. val을 학습에 넣지 않는 이유는 임계값을 val에서
  잡았기 때문이며, 이 선택으로 임계값의 독립성이 유지된다.
- 학습한 모델을 data/models/ 에 저장해 4단계 스크리닝에서 재학습 없이 쓴다.

입력:  experiment/01_chembl/flt3_split.csv
출력:  experiment/02_models/final_test_metrics_morgan.csv
       experiment/02_models/final_test_predictions_morgan.csv
       experiment/02_models/final_test_metadata.json
       data/models/morgan_rf_train.joblib, morgan_lr_train.joblib
"""
import os, json, platform
import numpy as np, pandas as pd
import sklearn, joblib, rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (roc_auc_score, average_precision_score,
                             precision_recall_curve, precision_score,
                             recall_score, f1_score)

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.join(os.path.dirname(__file__), "..")
OUT = os.path.join(ROOT, "experiment", "02_models")
MDL = os.path.join(ROOT, "data", "models")
os.makedirs(OUT, exist_ok=True); os.makedirs(MDL, exist_ok=True)
SEED, RADIUS, NBITS = 42, 2, 2048

df = pd.read_csv(os.path.join(ROOT, "experiment", "01_chembl", "flt3_split.csv"))
gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=NBITS)

def featurize(smiles):
    X, keep = [], []
    for s in smiles:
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
    sets[sp] = (X, d.loc[keep, "label"].to_numpy(),
                d.loc[keep].reset_index(drop=True))
    print(f"{sp}: n={X.shape[0]} bits={X.shape[1]} active={d.loc[keep,'label'].mean():.4f}")

Xtr, ytr, _ = sets["train"]
Xva, yva, _ = sets["val"]
Xte, yte, dte = sets["test"]

def ef(y, score, frac=0.05):
    n = max(1, int(round(len(y) * frac)))
    top = np.argsort(-score)[:n]
    return float(y[top].mean() / y.mean())

def val_threshold(y, p):
    prec, rec, thr = precision_recall_curve(y, p)
    f1 = np.divide(2 * prec * rec, prec + rec,
                   out=np.zeros_like(prec), where=(prec + rec) > 0)
    if len(thr) == 0:
        return 0.5
    return float(thr[int(np.nanargmax(f1[:-1]))])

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

models = {
    "Morgan+LogisticRegression": (
        LogisticRegression(max_iter=3000, C=1.0, random_state=SEED),
        "morgan_lr_train.joblib"),
    "Morgan+RandomForest": (
        RandomForestClassifier(n_estimators=500, min_samples_leaf=2,
                               random_state=SEED, n_jobs=-1),
        "morgan_rf_train.joblib"),
}

rows, thresholds = [], {}
for name, (clf, fname) in models.items():
    clf.fit(Xtr, ytr)
    pva = clf.predict_proba(Xva)[:, 1]
    t = val_threshold(yva, pva)
    thresholds[name] = t
    pte = clf.predict_proba(Xte)[:, 1]
    rows.append(report(name, "val", yva, pva, t))
    rows.append(report(name, "test", yte, pte, t))
    dte[f"pred_{name}"] = pte
    path = os.path.join(MDL, fname)
    joblib.dump({"model": clf, "radius": RADIUS, "nbits": NBITS,
                 "seed": SEED, "threshold_from_val": t,
                 "trained_on": "train split only"}, path, compress=3)
    print(f"saved {fname}: {os.path.getsize(path)/1024**2:.1f} MB  thr={t:.4f}")

met = pd.DataFrame(rows)
met.to_csv(os.path.join(OUT, "final_test_metrics_morgan.csv"), index=False)
dte.to_csv(os.path.join(OUT, "final_test_predictions_morgan.csv"), index=False)

with open(os.path.join(OUT, "final_test_metadata.json"), "w", encoding="utf-8") as f:
    json.dump({"fingerprint": f"Morgan radius={RADIUS}, nBits={NBITS}",
               "seed": SEED, "trained_on": "train split only",
               "threshold_rule": "val F1 maximum, applied unchanged to test",
               "thresholds": {k: round(v, 4) for k, v in thresholds.items()},
               "test_opened_once": True,
               "versions": {"python": platform.python_version(),
                            "numpy": np.__version__, "pandas": pd.__version__,
                            "scikit-learn": sklearn.__version__,
                            "rdkit": rdkit.__version__,
                            "joblib": joblib.__version__}},
              f, ensure_ascii=False, indent=2)

print()
print(met.to_string(index=False))