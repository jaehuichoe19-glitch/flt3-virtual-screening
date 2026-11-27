import sys
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score

preds, out = sys.argv[1], sys.argv[2]
p = pd.read_csv(preds)
v = pd.read_csv("data/interim/chemprop/val.csv")
assert len(p) == len(v), (len(p), len(v))
assert (p["smiles"].to_numpy() == v["smiles"].to_numpy()).all(), "행 순서 불일치"

prob = pd.to_numeric(p["label"], errors="coerce")
assert prob.notna().all(), "예측값 결측"
assert prob.between(0, 1).all(), ("확률 범위 아님", prob.min(), prob.max())
nonint = float(((prob != 0) & (prob != 1)).mean())
assert nonint > 0.5, "label 열이 예측이 아니라 정답으로 보임 (정수 비율 과다)"

y = v["label"].to_numpy()
pd.DataFrame({"y_true": y, "prob": prob.to_numpy()}).to_csv(
    out, index=False, encoding="utf-8-sig")
print("저장:", out, len(p), "행")
print("  prob 범위 %.4f ~ %.4f / 비정수 비율 %.3f" % (prob.min(), prob.max(), nonint))
print("  ROC-AUC %.4f / PR-AUC %.4f"
      % (roc_auc_score(y, prob), average_precision_score(y, prob)))
