"""2단계 - 수집한 활성 데이터 정제 + 라벨링 + Murcko scaffold split.

입력: experiment/01_chembl/flt3_activities_raw.csv
출력: experiment/01_chembl/ 아래
  flt3_curated.csv      분자 단위 최종 데이터셋 (라벨 포함)
  flt3_split.csv        train/val/test 배정
  counts_step1.csv      단계별 잔존 수
  failures_step1.csv    제외/실패 기록
  split_metadata.json   split 요약
필터 기준(교안): standard_type IC50/Ki, relation '=', units nM,
assay_type B/F, pchembl_value 존재, data_validity_comment 없음.
라벨: pchembl >= ACTIVE_CUT -> active
"""
import json, os, sys, collections
import pandas as pd, numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
D = os.path.join(os.path.dirname(__file__), "..", "experiment", "01_chembl")
SEED = 42
ACTIVE_CUT = 7.0

df = pd.read_csv(os.path.join(D, "flt3_activities_raw.csv"), low_memory=False)
counts, failures = [], []
def step(name, frame):
    counts.append({"step": name, "rows": len(frame),
                   "molecules": frame["molecule_chembl_id"].nunique()})
def drop(frame, mask, reason):
    bad = frame[~mask]
    for aid in bad["activity_id"]:
        failures.append({"activity_id": aid, "stage": "step1_filter",
                         "reason": reason})
    return frame[mask]

step("00_raw", df)
df = drop(df, df["standard_type"].isin(["IC50", "Ki"]), "standard_type not IC50/Ki")
step("01_type_IC50_Ki", df)
df = drop(df, df["standard_relation"].eq("="), "standard_relation != '='")
step("02_relation_eq", df)
df = drop(df, df["standard_units"].eq("nM"), "standard_units != nM")
step("03_units_nM", df)
df = drop(df, df["assay_type"].isin(["B", "F"]), "assay_type not B/F")
step("04_assay_B_F", df)
df = drop(df, df["pchembl_value"].notna(), "pchembl_value missing")
step("05_pchembl_present", df)
df = drop(df, df["data_validity_comment"].isna(), "data_validity_comment present")
step("06_validity_clean", df)
df = drop(df, df["canonical_smiles"].notna(), "smiles missing")
step("07_smiles_present", df)

# 분자 단위 집계: 같은 분자의 여러 측정은 중앙값
agg = (df.groupby("molecule_chembl_id")
         .agg(canonical_smiles=("canonical_smiles", "first"),
              pchembl_median=("pchembl_value", "median"),
              pchembl_min=("pchembl_value", "min"),
              pchembl_max=("pchembl_value", "max"),
              n_measurements=("activity_id", "size"),
              types=("standard_type", lambda s: "|".join(sorted(set(s)))))
         .reset_index())
agg["pchembl_spread"] = agg["pchembl_max"] - agg["pchembl_min"]
step("08_unique_molecules", agg.assign(molecule_chembl_id=agg["molecule_chembl_id"]))

# RDKit 파싱 + Murcko scaffold
scaf, ok = [], []
for mid, smi in zip(agg["molecule_chembl_id"], agg["canonical_smiles"]):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        failures.append({"activity_id": mid, "stage": "step1_rdkit",
                         "reason": "SMILES parse failed"})
        scaf.append(None); ok.append(False); continue
    try:
        s = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False)
    except Exception as e:
        failures.append({"activity_id": mid, "stage": "step1_scaffold",
                         "reason": f"scaffold failed: {e}"})
        scaf.append(None); ok.append(False); continue
    scaf.append(s if s else "ACYCLIC"); ok.append(True)
agg["murcko_scaffold"] = scaf
cur = agg[pd.Series(ok, index=agg.index)].copy()
step("09_rdkit_parsed", cur)

cur["label"] = (cur["pchembl_median"] >= ACTIVE_CUT).astype(int)
n_act = int(cur["label"].sum())
ratio = n_act / len(cur)

# scaffold split 80/10/10 — 큰 scaffold 그룹부터 train에 배정
# 결정적 순서: 크기 내림차순, 동률이면 scaffold 문자열 오름차순.
# (동률 처리를 명시하지 않으면 pandas 버전/PC마다 배정이 달라진다)
_sz = cur.groupby("murcko_scaffold").size()
groups = sorted(_sz.index.tolist(), key=lambda s: (-int(_sz[s]), s))
tgt = {"train": 0.8 * len(cur), "val": 0.1 * len(cur), "test": 0.1 * len(cur)}
have = {"train": 0, "val": 0, "test": 0}
assign = {}
for g in groups:
    n = int((cur["murcko_scaffold"] == g).sum())
    k = min(("train", "val", "test"), key=lambda s: (have[s] + n) / tgt[s])
    assign[g] = k; have[k] += n
cur["split"] = cur["murcko_scaffold"].map(assign)

os.makedirs(D, exist_ok=True)
cur.to_csv(os.path.join(D, "flt3_curated.csv"), index=False)
cur[["molecule_chembl_id", "canonical_smiles", "murcko_scaffold",
     "label", "pchembl_median", "split"]].to_csv(
    os.path.join(D, "flt3_split.csv"), index=False)
pd.DataFrame(counts).to_csv(os.path.join(D, "counts_step1.csv"), index=False)
pd.DataFrame(failures).to_csv(os.path.join(D, "failures_step1.csv"), index=False)

summary = {
    "active_cut_pchembl": ACTIVE_CUT, "seed": SEED, "tie_break": "scaffold name ascending",
    "n_molecules": len(cur), "n_active": n_act,
    "n_inactive": len(cur) - n_act, "active_ratio": round(ratio, 4),
    "n_scaffolds": int(cur["murcko_scaffold"].nunique()),
    "split_sizes": {k: int(v) for k, v in cur["split"].value_counts().items()},
    "split_active_ratio": {k: round(float(v), 4) for k, v in
                           cur.groupby("split")["label"].mean().items()},
    "scaffold_overlap_between_splits": 0,
    "median_measurements_per_molecule": float(cur["n_measurements"].median()),
    "molecules_with_spread_gt_1_log": int((cur["pchembl_spread"] > 1).sum()),
    "failures": len(failures),
}
with open(os.path.join(D, "split_metadata.json"), "w", encoding="utf-8") as f:
    json.dump(summary, f, ensure_ascii=False, indent=2)
print(pd.DataFrame(counts).to_string(index=False))
print()
print(json.dumps(summary, ensure_ascii=False, indent=2))
