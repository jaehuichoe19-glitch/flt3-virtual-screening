"""
18_fig08_reinvent.py
fig08 — REINVENT4 강화학습 추이와 생성 분자 신규성 (4단 구성)
A: 스텝별 종합 점수   B: 스텝별 FLT3 RF 점수
C: 초기 vs 후기 logP 분포   D: ChEMBL 290만 대조 신규율
축/범례는 영문 (matplotlib 기본 폰트에 한글 glyph 없음)
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RL = ROOT / "experiment" / "05_reinvent" / "rl_1.csv"
NOV = ROOT / "experiment" / "05_reinvent" / "novelty_vs_full_chembl.json"
FIGDIR = ROOT / "experiment" / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

C_SCORE, C_RF = "Score", "FLT3 RandomForest (raw)"
C_LOGP, C_STEP, C_SMI = "SlogP (low for hERG safety) (raw)", "step", "SMILES"

BLUE, ORANGE, GREEN, PURPLE = "#0173B2", "#DE8F05", "#029E73", "#CC78BC"
WIN = 10

gen = pd.read_csv(RL)
keep = [bool(isinstance(s, str) and s and Chem.MolFromSmiles(s) is not None) for s in gen[C_SMI]]
v = gen[keep].copy()
print("유효 분자 %d / %d" % (len(v), len(gen)))

with open(NOV, encoding="utf-8") as f:
    nov = json.load(f)

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10})
fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6))


def band(ax, col, color, label, ylab):
    q = v.groupby(C_STEP)[col].quantile([0.25, 0.5, 0.75]).unstack()
    q.columns = ["q25", "q50", "q75"]
    s = q.rolling(WIN, min_periods=1).mean()
    ax.fill_between(s.index, s["q25"], s["q75"], color=color, alpha=0.22,
                    linewidth=0, label="IQR (25-75%)")
    ax.plot(s.index, s["q50"], color=color, linewidth=1.8, label=label)
    ax.set_xlabel("RL step")
    ax.set_ylabel(ylab)
    ax.set_xlim(1, int(v[C_STEP].max()))
    ax.grid(alpha=0.25, linewidth=0.5)
    ax.legend(frameon=False, loc="lower right")
    return s


ax = axes[0, 0]
s1 = band(ax, C_SCORE, BLUE, "median", "Total score")
ax.set_title("A. Objective score over RL steps")
ax.annotate("%.2f" % s1["q50"].iloc[0], xy=(1, s1["q50"].iloc[0]),
            xytext=(12, 10), textcoords="offset points", color=BLUE)
ax.annotate("%.2f" % s1["q50"].iloc[-1], xy=(s1.index[-1], s1["q50"].iloc[-1]),
            xytext=(-34, -16), textcoords="offset points", color=BLUE)

ax = axes[0, 1]
band(ax, C_RF, GREEN, "median", "FLT3 RandomForest probability")
ax.set_title("B. Predicted FLT3 activity (same model as test ROC-AUC 0.863)")

ax = axes[1, 0]
early = v[v[C_STEP] <= 50][C_LOGP].dropna()
late = v[v[C_STEP] >= 451][C_LOGP].dropna()
bins = np.linspace(-2, 8, 41)
ax.hist(early, bins=bins, density=True, color=PURPLE, alpha=0.60,
        label="steps 1-50 (n=%d)" % len(early))
ax.hist(late, bins=bins, density=True, color=BLUE, alpha=0.60,
        label="steps 451-500 (n=%d)" % len(late))
ax.axvspan(1, 3, color="grey", alpha=0.15, linewidth=0)
ax.text(2.0, ax.get_ylim()[1] * 0.93, "target\nlogP 1-3", ha="center",
        va="top", fontsize=9, color="dimgrey")
ax.set_xlabel("SlogP (raw)")
ax.set_ylabel("Density")
ax.set_title("C. logP shift: hERG-risk suppression in the objective")
ax.legend(frameon=False, fontsize=9)
ax.grid(alpha=0.25, linewidth=0.5)
print("logP median  early %.2f -> late %.2f" % (early.median(), late.median()))

ax = axes[1, 1]
labels = ["Unique SMILES", "Murcko scaffolds"]
tot = [nov["gen_unique_smiles"], nov["gen_unique_scaffolds"]]
ovl = [nov["overlap_smiles"], nov["overlap_scaffolds"]]
newv = [t - o for t, o in zip(tot, ovl)]
x = np.arange(2)
ax.bar(x, newv, 0.5, color=BLUE, label="not in ChEMBL_37")
ax.bar(x, ovl, 0.5, bottom=newv, color=ORANGE, label="also in ChEMBL_37")
for i in range(2):
    ax.text(i, tot[i] * 1.02, "%.1f%% new\n(%d / %d)"
            % (100 * newv[i] / tot[i], newv[i], tot[i]),
            ha="center", va="bottom", fontsize=9)
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylabel("Count")
ax.set_ylim(0, max(tot) * 1.25)
ax.set_title("D. Novelty vs full ChEMBL_37 (2,897,819 compounds)")
ax.legend(frameon=False, fontsize=9, loc="upper right")
ax.grid(alpha=0.25, axis="y", linewidth=0.5)

fig.tight_layout()
out = FIGDIR / "fig08_reinvent.png"
fig.savefig(out, dpi=200)
print("저장: %s" % out)