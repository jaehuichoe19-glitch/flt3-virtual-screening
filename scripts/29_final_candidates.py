"""
29_final_candidates.py
ChEMBL 후보 39개 + 생성 후보 42개를 네 기준으로 종합해 최종 후보를 정한다.
네 기준: RF 활성 점수 / 도킹 CNN affinity / 적용 범위(최근접 Tanimoto) / ADMET 통과(이미 전원 통과)
종합 방식은 각 기준의 순위를 평균하는 단순 방식(가중치를 임의로 주지 않는다).
기준 물질 REF_AC220은 비교용으로 표에만 두고 순위 계산에서 제외한다.
출력: experiment/06_docking/final_candidates.csv
"""
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "experiment" / "06_docking"


def parse_docked(sdf_path):
    with open(sdf_path, "rb") as fh:
        mols = [m for m in Chem.ForwardSDMolSupplier(fh, removeHs=False, sanitize=False)
                if m is not None]
    rows = []
    for m in mols:
        p = m.GetPropsAsDict()
        rows.append({"name": m.GetProp("_Name") if m.HasProp("_Name") else None,
                     "affinity": p.get("minimizedAffinity"),
                     "cnn_pose": p.get("CNNscore"),
                     "cnn_affinity": p.get("CNNaffinity")})
    df = pd.DataFrame(rows)
    return (df.sort_values("cnn_affinity", ascending=False)
              .groupby("name", as_index=False).first())


gen_dock = parse_docked(D / "docked_generated.sdf")
print("생성 후보 도킹 %d종" % len(gen_dock))
gen_info = pd.read_csv(D / "generated_candidates_list.csv")
gen = gen_dock.merge(gen_info, on="name", how="left")
gen["source"] = "REINVENT"

chembl = pd.read_csv(D / "docking_results.csv")
ref = chembl[chembl["name"] == "REF_AC220"].copy()
ref["source"] = "기준물질"
chembl = chembl[chembl["name"] != "REF_AC220"].copy()
chembl["source"] = "ChEMBL"
print("ChEMBL 후보 %d종 / 기준 물질 %d종" % (len(chembl), len(ref)))

cols = ["name", "source", "rf_score", "cnn_affinity", "cnn_pose", "affinity",
        "nn_tanimoto", "smiles"]
for c in cols:
    for d in (gen, chembl, ref):
        if c not in d.columns:
            d[c] = None

cand = pd.concat([chembl[cols], gen[cols]], ignore_index=True)
print("종합 대상 %d종" % len(cand))

cand["rank_rf"] = cand["rf_score"].rank(ascending=False)
cand["rank_dock"] = cand["cnn_affinity"].rank(ascending=False)
cand["rank_domain"] = cand["nn_tanimoto"].rank(ascending=False)
cand["rank_mean"] = cand[["rank_rf", "rank_dock", "rank_domain"]].mean(axis=1)
cand = cand.sort_values("rank_mean").reset_index(drop=True)
cand.insert(0, "final_rank", range(1, len(cand) + 1))

out = pd.concat([cand, ref[cols]], ignore_index=True)
out.to_csv(D / "final_candidates.csv", index=False, encoding="utf-8-sig")

show = ["final_rank", "name", "source", "rf_score", "cnn_affinity",
        "nn_tanimoto", "rank_mean"]
print("\n[종합 상위 15]")
print(cand.head(15)[show].to_string(index=False))

print("\n[기준 물질]")
print(ref[["name", "cnn_affinity", "cnn_pose", "affinity"]].to_string(index=False))

top10 = cand.head(10)["source"].value_counts()
print("\n상위 10개 출처: %s" % top10.to_dict())
print("\n[각 기준 1위]")
for key, label in [("rf_score", "RF 활성"), ("cnn_affinity", "도킹"),
                   ("nn_tanimoto", "적용 범위")]:
    r = cand.loc[cand[key].idxmax()]
    print("  %-8s %s (%s) = %.3f" % (label, r["name"], r["source"], r[key]))

rv = float(ref["cnn_affinity"].iloc[0]) if len(ref) else None
if rv:
    print("\n기준 물질 CNN affinity %.3f 보다 높은 후보: %d종 / %d종"
          % (rv, (cand["cnn_affinity"] > rv).sum(), len(cand)))
print("\n저장: final_candidates.csv")