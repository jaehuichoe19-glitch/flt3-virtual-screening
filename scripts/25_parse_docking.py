"""
25_parse_docking.py
도킹 결과를 분자별로 정리한다.
gnina가 SDF에 기록한 속성(minimizedAffinity, CNNscore, CNNaffinity)을 읽어
분자마다 가장 좋은 자세를 고르고, RF 활성 점수·적용 범위와 함께 표로 만든다.
기준 물질 REF_AC220(quizartinib)과 비교해 해석한다.
출력: experiment/06_docking/docking_results.csv
"""
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "experiment" / "06_docking"
SDF = D / "docked_candidates.sdf"
LIST = D / "candidates_list.csv"

with open(SDF, "rb") as fh:
    mols = [m for m in Chem.ForwardSDMolSupplier(fh, removeHs=False, sanitize=False) if m is not None]
print("자세 %d개 읽음" % len(mols))
if mols:
    print("속성 이름: %s" % list(mols[0].GetPropsAsDict().keys()))

rows = []
for m in mols:
    p = m.GetPropsAsDict()
    rows.append({
        "name": m.GetProp("_Name") if m.HasProp("_Name") else None,
        "affinity": p.get("minimizedAffinity"),
        "cnn_pose": p.get("CNNscore"),
        "cnn_affinity": p.get("CNNaffinity"),
    })
poses = pd.DataFrame(rows)
poses.to_csv(D / "docking_all_poses.csv", index=False, encoding="utf-8-sig")
print("분자 %d종 / 자세 %d개" % (poses["name"].nunique(), len(poses)))

best = (poses.sort_values("cnn_affinity", ascending=False)
             .groupby("name", as_index=False).first())

info = pd.read_csv(LIST)
res = best.merge(info[["name", "rf_score", "nn_tanimoto", "smiles"]], on="name", how="left")
res = res.sort_values("cnn_affinity", ascending=False).reset_index(drop=True)
res.insert(0, "rank_dock", range(1, len(res) + 1))
res.to_csv(D / "docking_results.csv", index=False, encoding="utf-8-sig")

ref = res[res["name"] == "REF_AC220"]
cols = ["rank_dock", "name", "cnn_affinity", "cnn_pose", "affinity", "rf_score", "nn_tanimoto"]
print("\n[기준 물질]")
print(ref[cols].to_string(index=False))
print("\n[도킹 상위 10개]")
print(res.head(10)[cols].to_string(index=False))

if len(ref):
    rv = float(ref["cnn_affinity"].iloc[0])
    better = res[(res["cnn_affinity"] > rv) & (res["name"] != "REF_AC220")]
    print("\n기준 물질 CNN affinity %.3f — 이보다 높은 후보 %d개 / 39개" % (rv, len(better)))
print("\n저장: docking_results.csv")