from pathlib import Path
import pandas as pd
scaf = pd.concat([pd.read_parquet(p, columns=["chembl_id","scaffold"])
                  for p in sorted(Path("data/interim/scaffold_parts").glob("*.parquet"))],
                 ignore_index=True)
s = scaf.loc[scaf["scaffold"] != ""].groupby("scaffold").size().sort_values(ascending=False)
top = s.head(15).reset_index()
top.columns = ["scaffold_smiles", "n_molecules"]
top.to_csv("experiment/03_library/top_scaffolds.csv", index=False, encoding="utf-8-sig")
print(top.to_string(index=False))
