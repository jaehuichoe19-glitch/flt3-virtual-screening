"""
23_redock_rmsd.py  (v2)
재도킹 자세와 결정 구조 자세의 RMSD를 대칭을 고려해 계산한다.
gnina가 원자 순서를 바꾸므로 좌표를 1:1로 비교할 수 없어,
결정 구조 리간드에 도킹 결과의 결합 정보를 입혀(AssignBondOrdersFromTemplate)
같은 분자로 만든 뒤 CalcRMS로 계산한다.
CalcRMS는 두 분자를 겹쳐 맞추지 않고 제자리에서 비교하므로 재도킹 검증에 적합하다.
판정: 1위 자세 RMSD < 2.0 A 이면 통과.
출력: experiment/06_docking/redock_rmsd.csv
"""
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "experiment" / "06_docking"
REF = D / "ligand_A.pdb"
SDF = D / "redock_A.sdf"

with open(SDF, "rb") as fh:
    poses = [m for m in Chem.ForwardSDMolSupplier(fh, removeHs=True, sanitize=True) if m is not None]
print("도킹 자세 %d개 읽음" % len(poses))
if not poses:
    raise SystemExit("자세를 하나도 읽지 못했습니다.")

ref_raw = Chem.MolFromPDBBlock(REF.read_text(), sanitize=False, removeHs=True)
if ref_raw is None:
    raise SystemExit("결정 구조 리간드를 읽지 못했습니다.")
print("결정 구조 리간드 원자 %d개 / 도킹 자세 원자 %d개"
      % (ref_raw.GetNumAtoms(), poses[0].GetNumAtoms()))

try:
    ref = AllChem.AssignBondOrdersFromTemplate(poses[0], ref_raw)
except Exception as e:
    raise SystemExit("결합 정보 입히기 실패: %s" % e)
print("결합 정보 입히기 성공 — 두 분자를 같은 구조로 인식")

rows = []
for i, pose in enumerate(poses, 1):
    try:
        v = rdMolAlign.CalcRMS(pose, ref)
        rows.append({"mode": i, "rmsd_angstrom": round(v, 3)})
    except Exception as e:
        rows.append({"mode": i, "rmsd_angstrom": None})
        print("  mode %d 계산 실패: %s" % (i, e))

df = pd.DataFrame(rows)
df.to_csv(D / "redock_rmsd.csv", index=False, encoding="utf-8-sig")
print()
print(df.to_string(index=False))

ok = df.dropna(subset=["rmsd_angstrom"])
if len(ok):
    top = float(ok[ok["mode"] == 1]["rmsd_angstrom"].iloc[0])
    bi = int(ok.loc[ok["rmsd_angstrom"].idxmin(), "mode"])
    bv = float(ok["rmsd_angstrom"].min())
    print("\n1위 자세 RMSD : %.3f A" % top)
    print("최소 RMSD      : %.3f A (mode %d)" % (bv, bi))
    if top < 2.0:
        print("판정: 통과 — 1위 자세가 결정 구조를 재현했습니다.")
    elif bv < 2.0:
        print("판정: 부분 통과 — 1위는 아니지만 상위 자세 중 재현한 것이 있습니다.")
    else:
        print("판정: 불통과 — 원인 확인 전에는 후보 도킹으로 넘어가지 않습니다.")