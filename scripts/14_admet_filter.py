"""4단계 후반: 활성 점수 + ADMET으로 최종 shortlist를 만든다.

설계
- 필터는 상위 후보가 아니라 823,135개 전체에 먼저 적용한다. 활성 상위권은
  hERG/DILI 위험이 높아 먼저 자르면 남는 분자가 없기 때문이다.
- 두 기준을 모두 계산해 비교한다. A는 고정 임계값, B는 승인약 백분위 기준.
- ClinTox는 값의 방향(큰 쪽이 독성인지)을 문서로 확인하지 않았으므로
  필터에 쓰지 않고 분포만 기록한다.
- BBB_Martins는 AML이 혈액암이라 뇌 투과가 요건이 아니므로 제외한다.

출력: experiment/04_screening/admet_filter_counts.csv
      experiment/04_screening/shortlist_fixed.csv
      experiment/04_screening/shortlist_percentile.csv
      experiment/04_screening/shortlist_both.csv
      experiment/04_screening/admet_tradeoff.csv
      experiment/04_screening/clintox_distribution.csv
"""
import os, glob
import numpy as np, pandas as pd

ROOT = os.path.join(os.path.dirname(__file__), "..")
LIB = os.path.join(ROOT, "data", "interim", "library_reduced_parts")
OUT = os.path.join(ROOT, "experiment", "04_screening")
TOPK = 200

parts = sorted(glob.glob(os.path.join(LIB, "*.parquet")))
lib = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
scores = pd.read_parquet(os.path.join(OUT, "library_scores.parquet"))
df = lib.merge(scores, on="chembl_id", how="inner")
print(f"라이브러리 {len(lib)} / 점수 {len(scores)} / 병합 {len(df)}")

FIXED = [
    ("hERG < 0.5", df["hERG"] < 0.5),
    ("DILI < 0.5", df["DILI"] < 0.5),
    ("AMES < 0.5", df["AMES"] < 0.5),
    ("QED >= 0.5", df["QED"] >= 0.5),
    ("Caco2 > -5.5", df["Caco2_Wang"] > -5.5),
    ("Solubility > -6.0", df["Solubility_AqSolDB"] > -6.0),
]
PCT = [
    ("hERG pct <= 50", df["hERG_drugbank_approved_percentile"] <= 50),
    ("DILI pct <= 50", df["DILI_drugbank_approved_percentile"] <= 50),
    ("AMES pct <= 50", df["AMES_drugbank_approved_percentile"] <= 50),
    ("QED pct >= 50", df["QED_drugbank_approved_percentile"] >= 50),
]


def stepwise(name, conds):
    keep = pd.Series(True, index=df.index)
    rows = [{"기준": name, "조건": "입력", "통과": int(keep.sum()),
             "직전대비_제외": 0}]
    for label, c in conds:
        c = c.fillna(False)
        before = int(keep.sum())
        keep = keep & c
        rows.append({"기준": name, "조건": label, "통과": int(keep.sum()),
                     "직전대비_제외": before - int(keep.sum())})
    return keep, rows


keep_a, rows_a = stepwise("A 고정", FIXED)
keep_b, rows_b = stepwise("B 백분위", PCT)
keep_both = keep_a & keep_b
counts = pd.DataFrame(rows_a + rows_b + [
    {"기준": "A∩B", "조건": "두 기준 모두 통과", "통과": int(keep_both.sum()),
     "직전대비_제외": 0}])
counts.to_csv(os.path.join(OUT, "admet_filter_counts.csv"), index=False,
              encoding="utf-8-sig")

COLS = ["chembl_id", "smiles", "score", "QED", "molecular_weight", "logP",
        "tpsa", "hERG", "DILI", "AMES", "Caco2_Wang", "Solubility_AqSolDB",
        "Pgp_Broccatelli", "ClinTox", "murcko_scaffold"]


def shortlist(keep, fname):
    s = (df[keep].sort_values(["score", "chembl_id"], ascending=[False, True],
                              kind="mergesort")
         .head(TOPK)[COLS].reset_index(drop=True))
    s.insert(0, "rank", np.arange(1, len(s) + 1))
    s.to_csv(os.path.join(OUT, fname), index=False, encoding="utf-8-sig")
    return s


sa = shortlist(keep_a, "shortlist_fixed.csv")
sb = shortlist(keep_b, "shortlist_percentile.csv")
sboth = shortlist(keep_both, "shortlist_both.csv")

# 활성 순위를 얼마나 내려가야 안전한 분자가 나오는지
rank_all = df.sort_values(["score", "chembl_id"], ascending=[False, True],
                          kind="mergesort").reset_index(drop=True)
rank_all["rank"] = np.arange(1, len(rank_all) + 1)
trade = []
for name, keep in [("A 고정", keep_a), ("B 백분위", keep_b),
                   ("A∩B", keep_both)]:
    ids = set(df.loc[keep, "chembl_id"])
    hit = rank_all[rank_all["chembl_id"].isin(ids)]
    trade.append({"기준": name, "통과 분자 수": int(len(ids)),
                  "통과 분자 중 최고 활성 순위": int(hit["rank"].iloc[0]),
                  "그 분자의 점수": round(float(hit["score"].iloc[0]), 4),
                  "전체 1위 점수": round(float(rank_all["score"].iloc[0]), 4)})
trade = pd.DataFrame(trade)
trade.to_csv(os.path.join(OUT, "admet_tradeoff.csv"), index=False,
             encoding="utf-8-sig")

ct = df["ClinTox"].describe(percentiles=[0.1, 0.25, 0.5, 0.75, 0.9])
ct.to_frame("ClinTox").to_csv(os.path.join(OUT, "clintox_distribution.csv"),
                              encoding="utf-8-sig")

print()
print(counts.to_string(index=False))
print()
print(trade.to_string(index=False))
print()
print("A∩B 상위 10개:")
print(sboth.head(10)[["rank", "chembl_id", "score", "QED", "hERG", "DILI",
                      "AMES", "logP"]].to_string(index=False))
print()
print("ClinTox 분포 (필터에 쓰지 않음, 방향 미확인):")
print(ct.to_string())