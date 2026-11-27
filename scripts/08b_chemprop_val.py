import sys
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score

preds, out = sys.argv[1], sys.argv[2]
p = pd.read_csv(preds)
v = pd.read_csv("data/interim/chemprop/val.csv")
assert len(p) == len(v), (len(p), len(v))
assert (p["smiles"].to_numpy() == v["smiles"].to_numpy()).all(), "행 순서 불일치"
y = v["label"].to_numpy()

chosen, prob = None, None
for c in [x for x in p.columns if x.lower().startswith("pred")] + ["label"]:
    if c not in p.columns:
        continue
    s = pd.to_numeric(p[c], errors="coerce")
    if s.isna().any() or not s.between(0, 1).all():
        print("  건너뜀 %s (결측 또는 확률 범위 밖)" % c)
        continue
    if (s.to_numpy() == y).all():
        print("  건너뜀 %s (정답과 전 행 동일 = 입력 복사)" % c)
        continue
    chosen, prob = c, s
    break
assert chosen, "사용할 예측 열 없음. 열: %s" % list(p.columns)

pd.DataFrame({"y_true": y, "prob": prob.to_numpy()}).to_csv(
    out, index=False, encoding="utf-8-sig")
print("저장:", out, "| 사용 열:", chosen)
print("  prob %.4f ~ %.4f / 고유값 %d" % (prob.min(), prob.max(), prob.nunique()))
print("  ROC-AUC %.4f / PR-AUC %.4f"
      % (roc_auc_score(y, prob), average_precision_score(y, prob)))
