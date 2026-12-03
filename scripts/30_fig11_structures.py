"""
30_fig11_structures.py
fig11 — 최종 후보 구조 그림 (보고서 필수 항목 3번)
종합 상위 6개 + 기준 물질 quizartinib(AC220)을 한 장에 배치한다.
RDKit으로 각 분자를 PNG로 그린 뒤 matplotlib으로 배치한다
(MolsToGridImage는 버전에 따라 반환형이 달라 쓰지 않는다).
출력: experiment/figures/fig11_structures.png
"""
import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "experiment" / "06_docking"
FIG = ROOT / "experiment" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

N_TOP = 6
W, H = 620, 430

df = pd.read_csv(D / "final_candidates.csv")
ref = df[df["name"] == "REF_AC220"]
cand = df[df["name"] != "REF_AC220"].sort_values("final_rank").head(N_TOP)
items = list(cand.itertuples()) + list(ref.itertuples())
print("그릴 분자 %d개" % len(items))


def draw_png(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    d = rdMolDraw2D.MolDraw2DCairo(W, H)
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    return d.GetDrawingText()


ncol, nrow = 4, 2
fig, axes = plt.subplots(nrow, ncol, figsize=(16.5, 6.4))
axes = axes.ravel()

for ax in axes:
    ax.axis("off")

for ax, r in zip(axes, items):
    png = draw_png(r.smiles)
    if png is None:
        ax.text(0.5, 0.5, "draw failed\n%s" % r.name, ha="center", va="center")
        continue
    ax.imshow(plt.imread(io.BytesIO(png), format="png"))
    if r.name == "REF_AC220":
        title = "Reference: quizartinib (AC220)"
        sub = "docking CNN aff %.2f | known FLT3 inhibitor" % r.cnn_affinity
        color = "#029E73"
    else:
        src = "ChEMBL" if r.source == "ChEMBL" else "REINVENT (de novo)"
        title = "#%d  %s" % (int(r.final_rank), r.name)
        sub = "%s | RF %.3f | dock %.2f | sim %.3f" % (
            src, r.rf_score, r.cnn_affinity, r.nn_tanimoto)
        color = "#0173B2" if r.source == "ChEMBL" else "#CC78BC"
    ax.set_title(title, fontsize=11, color=color, pad=2)
    ax.text(0.5, -0.04, sub, transform=ax.transAxes, ha="center", va="top", fontsize=9)

fig.suptitle("Final candidates: top 6 by mean rank (activity / docking / applicability domain)",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.96])
out = FIG / "fig11_structures.png"
fig.savefig(out, dpi=200, bbox_inches="tight")
print("저장: %s" % out)
for r in items:
    print("  %-14s %s" % (r.name, r.smiles))