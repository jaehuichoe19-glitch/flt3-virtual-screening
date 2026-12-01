"""
16_analyze_reinvent.py
REINVENT4 생성 분자 분석 — 스텝별 추이 / 다양성 / 신규 골격 비율 / 상위 후보 추출
입력 : experiment/05_reinvent/rl_1.csv
       data/interim/library_reduced_parts/*.parquet  (비교 기준 라이브러리)
출력 : experiment/05_reinvent/ 아래 CSV 4개 + run_metadata_step5b.json
"""
import json
import time
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RL = ROOT / "experiment" / "05_reinvent" / "rl_1.csv"
LIB_DIR = ROOT / "data" / "interim" / "library_reduced_parts"
OUT = ROOT / "experiment" / "05_reinvent"
OUT.mkdir(parents=True, exist_ok=True)

C_STEP = "step"
C_SCORE = "Score"
C_SMI = "SMILES"
C_STATE = "SMILES_state"
C_RF = "FLT3 RandomForest (raw)"
C_LOGP = "SlogP (low for hERG safety) (raw)"
C_QED = "QED (raw)"
C_MW = "Molecular weight (raw)"
C_SA = "SA score (raw)"
C_ALERT = "Unwanted SMARTS"

REQUIRED = [C_STEP, C_SCORE, C_SMI, C_STATE, C_RF, C_LOGP, C_QED, C_MW, C_SA, C_ALERT]

t0 = time.time()
gen = pd.read_csv(RL)
missing = [c for c in REQUIRED if c not in gen.columns]
if missing:
    raise SystemExit("열 없음: %s\n실제 열: %s" % (missing, list(gen.columns)))
print("생성 분자 원본: %d행" % len(gen))


def canon(smi):
    if not isinstance(smi, str) or not smi:
        return None
    m = Chem.MolFromSmiles(smi)
    return None if m is None else Chem.MolToSmiles(m)


def scaf(smi):
    if not isinstance(smi, str) or not smi:
        return None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))


# --- 1. 유효성 집계 -------------------------------------------------
state_counts = gen[C_STATE].value_counts(dropna=False).sort_index()
print("SMILES_state 분포:\n%s" % state_counts.to_string())

gen["canon_smiles"] = [canon(s) for s in gen[C_SMI]]
n_parse_fail = int(gen["canon_smiles"].isna().sum())
print("RDKit 파싱 실패: %d건" % n_parse_fail)

valid = gen[gen["canon_smiles"].notna()].copy()
valid["gen_scaffold"] = [scaf(s) for s in valid["canon_smiles"]]

# --- 2. 스텝별 추이 -------------------------------------------------
agg = (
    valid.groupby(C_STEP)
    .agg(
        n_valid=(C_SCORE, "size"),
        score_mean=(C_SCORE, "mean"),
        score_median=(C_SCORE, "median"),
        rf_mean=(C_RF, "mean"),
        logp_mean=(C_LOGP, "mean"),
        qed_mean=(C_QED, "mean"),
        mw_mean=(C_MW, "mean"),
        sa_mean=(C_SA, "mean"),
        n_unique_smiles=("canon_smiles", "nunique"),
    )
    .reset_index()
)
total_per_step = gen.groupby(C_STEP).size().rename("n_generated")
agg = agg.merge(total_per_step, on=C_STEP, how="left")
agg["valid_frac"] = agg["n_valid"] / agg["n_generated"]
agg.to_csv(OUT / "reinvent_step_trend.csv", index=False, encoding="utf-8-sig")
print("스텝 수: %d  (첫 스텝 score_mean %.4f -> 마지막 %.4f)"
      % (len(agg), agg["score_mean"].iloc[0], agg["score_mean"].iloc[-1]))

# --- 3. 비교 기준 라이브러리 읽기 -----------------------------------
parts = sorted(LIB_DIR.glob("*.parquet"))
if not parts:
    raise SystemExit("parquet 없음: %s" % LIB_DIR)
lib_cols = pq.ParquetFile(parts[0]).schema.names
print("라이브러리 parquet 열: %s" % lib_cols)
for need in ("smiles", "murcko_scaffold"):
    if need not in lib_cols:
        raise SystemExit("라이브러리에 '%s' 열이 없음. 열 목록 확인 필요." % need)

lib_scaffolds = set()
lib_canon = set()
n_lib = 0
for i, p in enumerate(parts, 1):
    t = pd.read_parquet(p, columns=["smiles", "murcko_scaffold"])
    n_lib += len(t)
    lib_scaffolds.update(t["murcko_scaffold"].dropna().astype(str).tolist())
    lib_canon.update(x for x in (canon(s) for s in t["smiles"]) if x)
    print("  part %2d/%d  누적 %d행  (%.1f분)" % (i, len(parts), n_lib, (time.time() - t0) / 60))

# 골격 계산 방식이 같은지 확인 (다르면 신규율이 가짜로 높게 나옴)
chk = pd.read_parquet(parts[0], columns=["smiles", "murcko_scaffold"]).head(2000)
recomputed = [scaf(s) for s in chk["smiles"]]
ok = sum(1 for a, b in zip(recomputed, chk["murcko_scaffold"].astype(str)) if a == b)
agree = ok / len(chk)
print("골격 계산 방식 일치율(표본 2000): %.4f" % agree)
if agree < 0.95:
    print("  !! 경고: 저장된 murcko_scaffold와 계산 방식이 다릅니다. 신규율 해석 보류.")

# --- 4. 다양성 / 신규성 ---------------------------------------------
uniq_smiles = set(valid["canon_smiles"])
uniq_scaf = set(x for x in valid["gen_scaffold"] if x)
novel_smiles = uniq_smiles - lib_canon
novel_scaf = uniq_scaf - lib_scaffolds

summary = {
    "generated_rows": int(len(gen)),
    "valid_molecules": int(len(valid)),
    "rdkit_parse_fail": n_parse_fail,
    "unique_canonical_smiles": len(uniq_smiles),
    "unique_murcko_scaffolds": len(uniq_scaf),
    "library_rows": int(n_lib),
    "library_unique_scaffolds": len(lib_scaffolds),
    "novel_smiles": len(novel_smiles),
    "novel_smiles_frac": len(novel_smiles) / max(1, len(uniq_smiles)),
    "novel_scaffolds": len(novel_scaf),
    "novel_scaffolds_frac": len(novel_scaf) / max(1, len(uniq_scaf)),
    "scaffold_method_agreement": agree,
}
pd.DataFrame([summary]).to_csv(OUT / "reinvent_diversity.csv", index=False, encoding="utf-8-sig")
print("\n고유 SMILES %d / 고유 골격 %d" % (len(uniq_smiles), len(uniq_scaf)))
print("신규 SMILES %d (%.1f%%) / 신규 골격 %d (%.1f%%)"
      % (len(novel_smiles), 100 * summary["novel_smiles_frac"],
         len(novel_scaf), 100 * summary["novel_scaffolds_frac"]))

# 신규 골격 빈도 상위
nov = valid[valid["gen_scaffold"].isin(novel_scaf)]
nov_counts = (
    nov.groupby("gen_scaffold")
    .agg(n_molecules=(C_SCORE, "size"), best_score=(C_SCORE, "max"), best_rf=(C_RF, "max"))
    .sort_values(["n_molecules", "best_score"], ascending=[False, False])
    .reset_index()
)
nov_counts.head(50).to_csv(OUT / "reinvent_novel_scaffolds_top50.csv", index=False, encoding="utf-8-sig")

# --- 5. 상위 후보 추출 (내일 ADMET-AI 입력) --------------------------
cand = valid[valid[C_ALERT] == 1.0].copy()
cand = cand.sort_values([C_SCORE, C_RF], ascending=False)
cand = cand.drop_duplicates(subset="canon_smiles", keep="first")
by_score = cand.head(100)
by_rf = cand.sort_values(C_RF, ascending=False).head(100)
top = pd.concat([by_score, by_rf]).drop_duplicates(subset="canon_smiles", keep="first")
top = top.sort_values(C_SCORE, ascending=False).reset_index(drop=True)
top.insert(0, "gen_id", ["GEN%05d" % (i + 1) for i in range(len(top))])
top["is_novel_scaffold"] = top["gen_scaffold"].isin(novel_scaf)
keep = ["gen_id", "canon_smiles", "gen_scaffold", "is_novel_scaffold",
        C_SCORE, C_RF, C_LOGP, C_QED, C_MW, C_SA, C_STEP]
top[keep].to_csv(OUT / "reinvent_top_for_admet.csv", index=False, encoding="utf-8-sig")
print("상위 후보 %d개 저장 (alert 통과 %d개 중, 신규 골격 %d개)"
      % (len(top), len(cand), int(top["is_novel_scaffold"].sum())))

summary["top_candidates"] = int(len(top))
summary["alert_passed"] = int(len(cand))
summary["elapsed_min"] = round((time.time() - t0) / 60, 2)
summary["rdkit_version"] = Chem.rdBase.rdkitVersion
summary["pandas_version"] = pd.__version__
summary["library_parts"] = [p.name for p in parts]
with open(OUT / "run_metadata_step5b.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, ensure_ascii=False, indent=2)
print("\n완료 %.1f분" % ((time.time() - t0) / 60))