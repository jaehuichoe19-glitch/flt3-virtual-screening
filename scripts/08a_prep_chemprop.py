from pathlib import Path
import pandas as pd
d = Path("data/interim/chemprop"); d.mkdir(parents=True, exist_ok=True)
df = pd.read_csv("experiment/01_chembl/flt3_split.csv")
out = df[["canonical_smiles", "label", "split", "molecule_chembl_id"]].copy()
out.columns = ["smiles", "label", "split", "chembl_id"]
out.to_csv(d / "flt3_all.csv", index=False)
print(out["split"].value_counts().to_dict())
print("저장:", d / "flt3_all.csv", len(out))
