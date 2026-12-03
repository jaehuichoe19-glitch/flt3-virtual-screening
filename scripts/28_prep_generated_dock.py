"""
28_prep_generated_dock.py
생성 분자 중 ADMET A∩B 통과 + 적용 범위 >= 0.35 인 것을 도킹 후보로 준비한다.
RF 활성 점수는 generated_domain.csv에 없으므로 rl_1.csv에서 canonical SMILES로 붙인다.
3D 생성은 ChEMBL 후보(24번)와 동일: ETKDGv3 seed 42 + MMFF.
출력: experiment/06_docking/generated_candidates.sdf , generated_candidates_list.csv
"""
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "experiment" / "06_docking"
ADMET = ROOT / "experiment" / "05_reinvent" / "generated_admet_all.csv"
RL = ROOT / "experiment" / "05_reinvent" / "rl_1.csv"

NN_CUTOFF = 0.35
SEED = 42

df = pd.read_csv(ADMET)
sel = df[(df["pass_both"]) & (df["nn_tanimoto_to_train_active"] >= NN_CUTOFF)].copy()
print("ADMET 통과 %d개 중 적용 범위 >= %.2f 인 것 %d개"
      % (int(df["pass_both"].sum()), NN_CUTOFF, len(sel)))

rl = pd.read_csv(RL)
rf = {}
for smi, score in zip(rl["SMILES"], rl["FLT3 RandomForest (raw)"]):
    if not isinstance(smi, str):
        continue
    m = Chem.MolFromSmiles(smi)
    if m is None:
        continue
    c = Chem.MolToSmiles(m)
    if c not in rf or score > rf[c]:
        rf[c] = score
sel["rf_score"] = sel["canon_smiles"].map(rf)
print("RF 점수 연결: %d/%d" % (sel["rf_score"].notna().sum(), len(sel)))
print("RF 점수 중앙값 %.3f / 최대 %.3f"
      % (sel["rf_score"].median(), sel["rf_score"].max()))

sel = sel.sort_values("rf_score", ascending=False).reset_index(drop=True)

blocks, rows, fails = [], [], []
for r in sel.itertuples():
    mol = Chem.MolFromSmiles(r.canon_smiles)
    if mol is None:
        fails.append((r.gen_id, "SMILES 파싱 실패"))
        continue
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        fails.append((r.gen_id, "3D 좌표 생성 실패"))
        continue
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception as e:
        fails.append((r.gen_id, "MMFF 경고: %s" % e))
    mol.SetProp("_Name", r.gen_id)
    blocks.append(Chem.MolToMolBlock(mol))
    rows.append({"name": r.gen_id, "smiles": r.canon_smiles,
                 "rf_score": r.rf_score,
                 "nn_tanimoto": r.nn_tanimoto_to_train_active,
                 "logp": r.logp, "hERG": r.hERG, "DILI": r.DILI,
                 "AMES": r.AMES, "QED": r.QED})

(D / "generated_candidates.sdf").write_text("".join(b + "$$$$\n" for b in blocks))
out = pd.DataFrame(rows)
out.to_csv(D / "generated_candidates_list.csv", index=False, encoding="utf-8-sig")

print("\n3D 생성 성공 %d개 / 실패 %d개" % (len(blocks), len(fails)))
for n, msg in fails:
    print("  실패: %s — %s" % (n, msg))
print("\n[RF 활성 점수 상위 10]")
print(out.head(10)[["name", "rf_score", "nn_tanimoto", "logp", "QED"]].to_string(index=False))