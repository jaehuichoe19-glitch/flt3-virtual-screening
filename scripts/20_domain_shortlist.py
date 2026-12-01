"""
20_domain_shortlist.py
① 11/28 ADMET 필터를 전체 집합으로 다시 적용해 A∩B 전량(4,689 예상)을 복원한다.
   - 새로 계산한 단계별 개수를 admet_filter_counts.csv와 자동 대조한다.
② 통과 분자마다 학습 활성 분자와의 최근접 Tanimoto(적용 범위 지표)를 계산한다.
③ 활성 + 안전성 + 적용 범위 세 기준을 함께 만족하는 후보를 정리한다.
출력: experiment/04_screening/shortlist_both_full.csv , shortlist_domain_counts.csv
      experiment/04_screening/shortlist_domain_top50.csv
"""
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
SCORES = ROOT / "experiment" / "04_screening" / "library_scores.parquet"
LIB_DIR = ROOT / "data" / "interim" / "library_reduced_parts"
COUNTS = ROOT / "experiment" / "04_screening" / "admet_filter_counts.csv"
SPLIT = ROOT / "experiment" / "01_chembl" / "flt3_split.csv"
OUT = ROOT / "experiment" / "04_screening"

NEED = ["chembl_id", "smiles", "molecular_weight", "logP", "QED", "tpsa",
        "hERG", "DILI", "AMES", "Caco2_Wang", "Solubility_AqSolDB",
        "ClinTox", "murcko_scaffold",
        "hERG_drugbank_approved_percentile", "DILI_drugbank_approved_percentile",
        "AMES_drugbank_approved_percentile", "QED_drugbank_approved_percentile"]

MFPGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
t0 = time.time()

sc = pd.read_parquet(SCORES)
print("점수 %d행" % len(sc))

parts = sorted(LIB_DIR.glob("*.parquet"))
frames = []
for i, p in enumerate(parts, 1):
    frames.append(pd.read_parquet(p, columns=NEED))
    print("  part %2d/%d  (%.1f분)" % (i, len(parts), (time.time() - t0) / 60))
lib = pd.concat(frames, ignore_index=True)
del frames
print("라이브러리 %d행" % len(lib))

df = lib.merge(sc, on="chembl_id", how="inner")
if len(df) != len(lib):
    print("!! 병합 후 행 수가 다름: %d -> %d" % (len(lib), len(df)))
print("병합 %d행  (%.1f분)" % (len(df), (time.time() - t0) / 60))

# --- A 기준 (고정 임계값) -------------------------------------------
rows = [("A 고정", "입력", len(df))]
a = df[df["hERG"] < 0.5]
rows.append(("A 고정", "hERG < 0.5", len(a)))
a = a[a["DILI"] < 0.5]
rows.append(("A 고정", "DILI < 0.5", len(a)))
a = a[a["AMES"] < 0.5]
rows.append(("A 고정", "AMES < 0.5", len(a)))
a = a[a["QED"] >= 0.5]
rows.append(("A 고정", "QED >= 0.5", len(a)))
a = a[a["Caco2_Wang"] > -5.5]
rows.append(("A 고정", "Caco2 > -5.5", len(a)))
a = a[a["Solubility_AqSolDB"] > -6.0]
rows.append(("A 고정", "Solubility > -6.0", len(a)))

# --- B 기준 (승인 약물 백분위) --------------------------------------
rows.append(("B 백분위", "입력", len(df)))
b = df[df["hERG_drugbank_approved_percentile"] <= 50]
rows.append(("B 백분위", "hERG pct <= 50", len(b)))
b = b[b["DILI_drugbank_approved_percentile"] <= 50]
rows.append(("B 백분위", "DILI pct <= 50", len(b)))
b = b[b["AMES_drugbank_approved_percentile"] <= 50]
rows.append(("B 백분위", "AMES pct <= 50", len(b)))
b = b[b["QED_drugbank_approved_percentile"] >= 50]
rows.append(("B 백분위", "QED pct >= 50", len(b)))

both = df[df["chembl_id"].isin(set(a["chembl_id"]) & set(b["chembl_id"]))].copy()
rows.append(("A∩B", "두 기준 모두 통과", len(both)))

new = pd.DataFrame(rows, columns=["기준", "조건", "통과"])
old = pd.read_csv(COUNTS)
chk = new.merge(old[["기준", "조건", "통과"]], on=["기준", "조건"],
                how="left", suffixes=("_신규", "_기존"))
chk["일치"] = chk["통과_신규"] == chk["통과_기존"]
print("\n[11/28 개수와 대조]")
print(chk.to_string(index=False))
if not chk["일치"].all():
    raise SystemExit("개수 불일치 — 임계값이나 열 처리가 11/28과 다릅니다. 중단.")
print("→ 전 단계 개수 일치. 11/28 필터를 정확히 재현했습니다.")

# --- 적용 범위: 학습 활성과의 최근접 Tanimoto ------------------------
sp = pd.read_csv(SPLIT)
tr_act = sp[(sp["split"] == "train") & (sp["label"] == 1)]["canonical_smiles"]
ref = []
for s in tr_act:
    m = Chem.MolFromSmiles(s)
    if m is not None:
        ref.append(MFPGEN.GetFingerprint(m))
print("\n학습 활성 기준 분자 %d개" % len(ref))

nn = np.full(len(both), np.nan)
smis = both["smiles"].tolist()
for i, s in enumerate(smis):
    m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
    if m is None:
        continue
    nn[i] = max(DataStructs.BulkTanimotoSimilarity(MFPGEN.GetFingerprint(m), ref))
    if (i + 1) % 1000 == 0:
        print("  %d/%d  (%.1f분)" % (i + 1, len(smis), (time.time() - t0) / 60))
both["nn_tanimoto_to_train_active"] = nn
both = both.sort_values("score", ascending=False).reset_index(drop=True)
both.insert(0, "rank_score", np.arange(1, len(both) + 1))
both.to_csv(OUT / "shortlist_both_full.csv", index=False, encoding="utf-8-sig")
print("\nshortlist_both_full.csv 저장: %d행" % len(both))

# --- 임계값별 생존 수 ------------------------------------------------
res = []
for thr in [0.25, 0.30, 0.35, 0.40, 0.45, 0.50]:
    sub = both[both["nn_tanimoto_to_train_active"] >= thr]
    res.append({
        "nn_threshold": thr,
        "n": len(sub),
        "best_score": sub["score"].max() if len(sub) else np.nan,
        "best_rank_score": int(sub["rank_score"].min()) if len(sub) else -1,
        "median_logP": sub["logP"].median() if len(sub) else np.nan,
    })
rtab = pd.DataFrame(res)
rtab.to_csv(OUT / "shortlist_domain_counts.csv", index=False, encoding="utf-8-sig")
print("\n[적용 범위 임계값별 생존]")
print(rtab.to_string(index=False))

q = both["nn_tanimoto_to_train_active"]
print("\nA∩B 전량 최근접 Tanimoto: 중앙값 %.3f / 95%% %.3f / 최대 %.3f"
      % (q.median(), q.quantile(0.95), q.max()))

top = both.sort_values(["nn_tanimoto_to_train_active", "score"], ascending=False).head(50)
top.to_csv(OUT / "shortlist_domain_top50.csv", index=False, encoding="utf-8-sig")
print("shortlist_domain_top50.csv 저장 (유사도 상위 50개)")
print("\n완료 %.1f분" % ((time.time() - t0) / 60))