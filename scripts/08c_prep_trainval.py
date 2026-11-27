import pandas as pd
from pathlib import Path
d = Path("data/interim/chemprop")
df = pd.read_csv(d / "flt3_all.csv")
tv = df.loc[df["split"].isin(["train", "val"])]
tv.to_csv(d / "flt3_trainval.csv", index=False)
print(tv["split"].value_counts().to_dict(), "->", d / "flt3_trainval.csv")
