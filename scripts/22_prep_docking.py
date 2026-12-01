"""
22_prep_docking.py
4XUF에서 도킹 입력을 준비한다. A 사슬만 사용한다.
출력(experiment/06_docking/):
  receptor_A.pdb : A 사슬 단백질 원자(ATOM)만
  ligand_A.pdb   : A 사슬 P30 = quizartinib(AC220), 40원자
  prep_metadata.json : 원자 수, 리간드 중심 좌표, 크기
※ 도킹 상자는 gnina의 --autobox_ligand 로 ligand_A.pdb에서 자동 계산한다.
   여기 적는 좌표는 기록·확인용.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PDB = ROOT / "data" / "docking" / "4XUF.pdb"
OUT = ROOT / "experiment" / "06_docking"
OUT.mkdir(parents=True, exist_ok=True)

CHAIN = "A"
LIG = "P30"

rec_lines, lig_lines = [], []
xs, ys, zs = [], [], []
elements = {}

for line in PDB.read_text().splitlines():
    if len(line) < 54:
        continue
    rec = line[:6].strip()
    resname = line[17:20].strip()
    chain = line[21:22]
    if rec == "ATOM" and chain == CHAIN:
        rec_lines.append(line)
    elif rec == "HETATM" and chain == CHAIN and resname == LIG:
        lig_lines.append(line)
        xs.append(float(line[30:38]))
        ys.append(float(line[38:46]))
        zs.append(float(line[46:54]))
        el = line[76:78].strip() or line[12:16].strip()[:1]
        elements[el] = elements.get(el, 0) + 1

if not lig_lines:
    raise SystemExit("리간드를 찾지 못했습니다. 사슬·코드 확인 필요.")

(OUT / "receptor_A.pdb").write_text("\n".join(rec_lines) + "\nTER\nEND\n")
(OUT / "ligand_A.pdb").write_text("\n".join(lig_lines) + "\nTER\nEND\n")

center = [sum(v) / len(v) for v in (xs, ys, zs)]
size = [max(v) - min(v) for v in (xs, ys, zs)]
meta = {
    "source_pdb": "4XUF",
    "resolution_angstrom": 3.20,
    "chain_used": CHAIN,
    "ligand_code": LIG,
    "ligand_name_from_hetnam": "quizartinib (AC220)",
    "receptor_atoms": len(rec_lines),
    "ligand_atoms": len(lig_lines),
    "ligand_elements": elements,
    "ligand_center_xyz": [round(c, 3) for c in center],
    "ligand_extent_xyz": [round(s, 3) for s in size],
}
(OUT / "prep_metadata.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2))

print("수용체 원자 %d / 리간드 원자 %d" % (len(rec_lines), len(lig_lines)))
print("리간드 원소 구성: %s" % elements)
print("리간드 중심 (x, y, z) = %.2f, %.2f, %.2f" % tuple(center))
print("리간드 크기 (x, y, z) = %.2f, %.2f, %.2f" % tuple(size))