import pandas as pd
from pathlib import Path
from sklearn.metrics import roc_auc_score, average_precision_score

O = Path("experiment/02_models")
internal = pd.read_csv(O / "chemprop_run_summary.csv")
files = {"run1 (default)": "chemprop_val_predictions.csv",
         "run2 (tuned)": "chemprop2_val_predictions.csv"}
rows = []
for run, f in files.items():
    d = pd.read_csv(O / f)
    y, s = d["y_true"].to_numpy(), d["prob"].to_numpy()
    i = internal.loc[internal["run"] == run]
    rows.append({"run": run,
                 "chemprop_log_prc": float(i["best_val_prc"].iloc[0]) if len(i) else None,
                 "sklearn_prc": round(average_precision_score(y, s), 4),
                 "chemprop_log_roc": float(i["best_val_roc"].iloc[0]) if len(i) else None,
                 "sklearn_roc": round(roc_auc_score(y, s), 4)})
t = pd.DataFrame(rows)
t["prc_diff"] = (t["chemprop_log_prc"] - t["sklearn_prc"]).round(4)
t["roc_diff"] = (t["chemprop_log_roc"] - t["sklearn_roc"]).round(4)
t.to_csv(O / "chemprop_metric_discrepancy.csv", index=False, encoding="utf-8-sig")
print(t.to_string(index=False))
