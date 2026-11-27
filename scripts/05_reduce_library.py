import time, json, sys
from collections import Counter
from pathlib import Path
import pandas as pd

ADMET_PATH  = Path(r"C:\Users\DS\딥러닝\chembl_37_admet_ai_predictions.csv")
SMILES_PATH = Path(r"C:\Users\DS\딥러닝\01_데이터셋\chembl_37_id_smiles\chembl_37_id_smiles.txt")
OUT_DIR   = Path("experiment/03_library")
PARTS_DIR = Path("data/interim/library_filtered_parts")
OUT_DIR.mkdir(parents=True, exist_ok=True)
PARTS_DIR.mkdir(parents=True, exist_ok=True)

CHUNK = 200_000
SOL_MIN, SOL_MAX = -13.0, 2.0
RO5_MAX_VIOLATIONS = 1

REQUIRED = ["chembl_id","smiles","molecular_weight","logP",
            "hydrogen_bond_acceptors","hydrogen_bond_donors","Lipinski",
            "PAINS_alert","BRENK_alert","Solubility_AqSolDB"]
OPTIONAL = ["QED","tpsa","hERG","AMES","DILI","ClinTox",
            "Caco2_Wang","BBB_Martins","Pgp_Broccatelli"]
PCT = "_drugbank_approved_percentile"
NUM_CORE = ["molecular_weight","logP","hydrogen_bond_acceptors",
            "hydrogen_bond_donors","Lipinski"]

print("=== 0) 헤더 확인 ===", flush=True)
header = pd.read_csv(ADMET_PATH, nrows=0).columns.tolist()
print("전체 열 수:", len(header))

miss = [c for c in REQUIRED if c not in header]
if miss:
    print("필수 열 없음 ->", miss)
    print("중단합니다. 헤더 앞부분:", header[:20])
    sys.exit(1)
print("필수 열", len(REQUIRED), "개 전부 확인")

opt_present = [c for c in OPTIONAL if c in header]
pct_present = [c for c in header
               if c.endswith(PCT) and c[:-len(PCT)] in OPTIONAL + ["Solubility_AqSolDB"]]
print("추가로 가져올 열:", len(opt_present), "+ percentile", len(pct_present))

usecols = list(dict.fromkeys(REQUIRED + opt_present + pct_present))
(OUT_DIR / "header_check_step3.json").write_text(json.dumps(
    {"total_columns": len(header), "required": REQUIRED,
     "optional_present": opt_present, "percentile_present": pct_present,
     "usecols": usecols}, ensure_ascii=False, indent=2), encoding="utf-8")

print()
print("=== 1~3) 조각 단위로 필터 ===", flush=True)
t0 = time.time()
n_raw = n_allna = n_sol_bad = 0
n_ro5_rm = n_ro5_na = n_pains_rm = n_brenk_rm = n_final = 0
dup_within = dup_across = 0
all_ids = set()
allna_rows, sol_rows = [], []
lip_c, pains_c, brenk_c = Counter(), Counter(), Counter()

reader = pd.read_csv(ADMET_PATH, usecols=usecols, chunksize=CHUNK,
                     dtype={"chembl_id": "str", "smiles": "str"})

for i, ch in enumerate(reader, start=1):
    n_raw += len(ch)

    ids = ch["chembl_id"].tolist()
    s = set(ids)
    dup_within += len(ids) - len(s)
    dup_across += len(all_ids & s)
    all_ids |= s

    m = ch[NUM_CORE].isna().all(axis=1)
    if m.any():
        n_allna += int(m.sum())
        allna_rows.append(ch.loc[m, ["chembl_id", "smiles"]])
    ch = ch.loc[~m].copy()

    sol = pd.to_numeric(ch["Solubility_AqSolDB"], errors="coerce")
    bad = sol.notna() & ((sol < SOL_MIN) | (sol > SOL_MAX))
    if bad.any():
        n_sol_bad += int(bad.sum())
        sol_rows.append(ch.loc[bad, ["chembl_id", "Solubility_AqSolDB"]])
        ch.loc[bad, "Solubility_AqSolDB"] = None

    lip = pd.to_numeric(ch["Lipinski"], errors="coerce")
    lip_c.update(lip.dropna().astype(int).tolist())
    viol = 4 - lip
    keep = (viol <= RO5_MAX_VIOLATIONS).fillna(False)
    n_ro5_na += int(viol.isna().sum())
    n_ro5_rm += int((~keep).sum())
    ch = ch.loc[keep].copy()

    pa = pd.to_numeric(ch["PAINS_alert"], errors="coerce")
    pains_c.update(pa.dropna().astype(int).tolist())
    keep = (pa == 0).fillna(False)
    n_pains_rm += int((~keep).sum())
    ch = ch.loc[keep].copy()

    br = pd.to_numeric(ch["BRENK_alert"], errors="coerce")
    brenk_c.update(br.dropna().astype(int).tolist())
    keep = (br == 0).fillna(False)
    n_brenk_rm += int((~keep).sum())
    ch = ch.loc[keep].copy()

    if len(ch):
        ch.to_parquet(PARTS_DIR / f"part_{i:05d}.parquet", index=False)
        n_final += len(ch)

    if i == 1 or i % 5 == 0:
        print(f"[{i:3d}] 읽음 {n_raw:,}  생존 {n_final:,}  경과 {(time.time()-t0)/60:.1f}분",
              flush=True)

print(f"필터 완료. 경과 {(time.time()-t0)/60:.1f}분", flush=True)

print()
print("=== 4) 누락 ID 대조 ===", flush=True)
smi_ids = set()
with open(SMILES_PATH, encoding="utf-8") as f:
    f.readline()
    for line in f:
        p = line.split()
        if p:
            smi_ids.add(p[0])
print("SMILES 파일 화합물:", f"{len(smi_ids):,}")
print("ADMET CSV 고유 ID:", f"{len(all_ids):,}")

missing = sorted(smi_ids - all_ids)
extra   = sorted(all_ids - smi_ids)
print("ADMET에 없는 ID:", len(missing), missing[:10])
print("SMILES에 없는 ID:", len(extra), extra[:10])
print("중복 ID (조각 내/조각 간):", dup_within, "/", dup_across)

pd.DataFrame({"chembl_id": missing, "status": "ADMET_CSV에_없음"}).to_csv(
    OUT_DIR / "missing_ids_step3.csv", index=False, encoding="utf-8-sig")

rows = [
    ("00_ADMET_CSV_전체행", n_raw, "배포 CSV 실측"),
    ("01_전체결측_제외", -n_allna, "핵심 수치열 전부 결측"),
    ("02_결측제외후", n_raw - n_allna, ""),
    ("03_Ro5위반2개이상_제외", -n_ro5_rm, f"(Lipinski 결측 {n_ro5_na}건 포함)"),
    ("04_Ro5통과", n_raw - n_allna - n_ro5_rm, "위반 1개 이하"),
    ("05_PAINS경고_제외", -n_pains_rm, ""),
    ("06_BRENK경고_제외", -n_brenk_rm, "PAINS 통과분에 적용"),
    ("07_최종생존", n_final, "scaffold 축소 전"),
    ("note_용해도이상치", n_sol_bad, f"범위 [{SOL_MIN},{SOL_MAX}] 밖 -> NA 처리, 행은 유지"),
]
pd.DataFrame(rows, columns=["stage", "count", "note"]).to_csv(
    OUT_DIR / "counts_step3.csv", index=False, encoding="utf-8-sig")

if allna_rows:
    pd.concat(allna_rows).to_csv(OUT_DIR / "failures_step3_allna.csv",
                                 index=False, encoding="utf-8-sig")
if sol_rows:
    pd.concat(sol_rows).to_csv(OUT_DIR / "failures_step3_solubility.csv",
                               index=False, encoding="utf-8-sig")

pd.DataFrame(
    [("Lipinski", k, v) for k, v in sorted(lip_c.items())] +
    [("PAINS_alert", k, v) for k, v in sorted(pains_c.items())] +
    [("BRENK_alert", k, v) for k, v in sorted(brenk_c.items())],
    columns=["column", "value", "count"]
).to_csv(OUT_DIR / "value_counts_step3.csv", index=False, encoding="utf-8-sig")

import sklearn, rdkit
(OUT_DIR / "run_metadata_step3.json").write_text(json.dumps({
    "admet_csv": str(ADMET_PATH), "admet_csv_bytes": ADMET_PATH.stat().st_size,
    "smiles_txt": str(SMILES_PATH),
    "chunk": CHUNK, "sol_range": [SOL_MIN, SOL_MAX],
    "ro5_max_violations": RO5_MAX_VIOLATIONS,
    "elapsed_min": round((time.time()-t0)/60, 2),
    "pandas": pd.__version__, "rdkit": rdkit.__version__,
    "parts_dir": str(PARTS_DIR), "survivors": n_final,
}, ensure_ascii=False, indent=2), encoding="utf-8")

print()
print("=== 요약 ===")
for s, c, n in rows:
    print(f"{s:28s} {c:>12,}  {n}")
print()
print("생존 분자:", f"{n_final:,}")
print("결과:", OUT_DIR)
