"""
24_prep_candidates.py
도킹할 후보의 3차원 구조를 만든다.
대상: shortlist A∩B 중 적용 범위(최근접 Tanimoto) >= 0.35 인 39개
      + 기준 물질 quizartinib(AC220) — 후보와 동일한 방법으로 3D 생성 (비교 기준)
출력: experiment/06_docking/candidates.sdf , candidates_list.csv
※ RDKit에 파일 경로를 직접 주지 않고 파이썬이 읽고 쓴다 (한글 경로 회피).
"""
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "experiment" / "06_docking"
SHORT = ROOT / "experiment" / "04_screening" / "shortlist_both_full.csv"
REDOCK = D / "redock_A.sdf"

NN_CUTOFF = 0.35
SEED = 42

sh = pd.read_csv(SHORT)
sel = sh[sh["nn_tanimoto_to_train_active"] >= NN_CUTOFF].copy()
sel = sel.sort_values("score", ascending=False).reset_index(drop=True)
print("후보 %d개 (nn >= %.2f)" % (len(sel), NN_CUTOFF))

with open(REDOCK, "rb") as fh:
    ref_pose = next(Chem.ForwardSDMolSupplier(fh, removeHs=True, sanitize=True))
ref_smiles = Chem.MolToSmiles(ref_pose)
print("기준 물질 SMILES: %s" % ref_smiles)

targets = [("REF_AC220", ref_smiles, None, None)]
for r in sel.itertuples():
    targets.append((r.chembl_id, r.smiles, r.score, r.nn_tanimoto_to_train_active))

blocks, rows, fails = [], [], []
for name, smi, score, nn in targets:
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        fails.append((name, "SMILES 파싱 실패"))
        continue
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        fails.append((name, "3D 좌표 생성 실패"))
        continue
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception as e:
        fails.append((name, "MMFF 최적화 경고: %s" % e))
    mol.SetProp("_Name", name)
    blocks.append(Chem.MolToMolBlock(mol))
    rows.append({"name": name, "smiles": smi, "rf_score": score,
                 "nn_tanimoto": nn, "n_atoms": mol.GetNumAtoms()})

(D / "candidates.sdf").write_text("".join(b + "$$$$\n" for b in blocks))
pd.DataFrame(rows).to_csv(D / "candidates_list.csv", index=False, encoding="utf-8-sig")

print("\n3D 생성 성공 %d개 / 실패 %d개" % (len(blocks), len(fails)))
for n, msg in fails:
    print("  실패: %s — %s" % (n, msg))
print("저장: candidates.sdf (%d개), candidates_list.csv" % len(blocks))