"""
31_fig10_final.py
fig10 — 최종 후보 종합 (3단)
A: RF 활성 점수 vs 도킹 CNN affinity
B: 적용 범위(최근접 Tanimoto) vs 도킹 CNN affinity
C: 종합 상위 15개 평균 순위 막대
기준 물질 quizartinib은 RF 점수·적용 범위가 없으므로(학습 데이터 자신) 점이 아니라
가로 기준선으로 표시한다.
출력: experiment/figures/fig10_final_ranking.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "experiment" / "06_docking"
FIG = ROOT / "experiment" / "figures"

BLUE, PURPLE, GREEN = "#0173B2", "#CC78BC", "#029E73"

df = pd.read_csv(D / "final_candidates.csv")
ref = df[df["name"] == "REF_AC220"]
cand = df[df["name"] != "REF_AC220"].copy()
ref_dock = float(ref["cnn_affinity"].iloc[0])
print("후보 %d종 / 기준 물질 도킹 %.3f" % (len(cand), ref_dock))

ch = cand[cand["source"] == "ChEMBL"]
gn = cand[cand["source"] == "REINVENT"]
print("ChEMBL %d / REINVENT %d" % (len(ch), len(gn)))

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10})
fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))


def scatter(ax, xcol, xlabel, title):
    ax.scatter(ch[xcol], ch["cnn_affinity"], s=46, color=BLUE, alpha=0.85,
               edgecolor="white", linewidth=0.6, label="ChEMBL (n=%d)" % len(ch))
    ax.scatter(gn[xcol], gn["cnn_affinity"], s=46, color=PURPLE, alpha=0.85,
               edgecolor="white", linewidth=0.6, label="REINVENT (n=%d)" % len(gn))
    ax.axhline(ref_dock, color=GREEN, linestyle="--", linewidth=1.3)
    ax.text(ax.get_xlim()[0], ref_dock, " quizartinib %.2f" % ref_dock,
            color=GREEN, fontsize=9, va="bottom", ha="left")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Docking CNN affinity")
    ax.set_title(title)
    ax.grid(alpha=0.25, linewidth=0.5)
    ax.legend(frameon=False, fontsize=9, loc="lower right")


ax = axes[0]
scatter(ax, "rf_score", "RF activity score (model used as RL objective)",
        "A. Activity vs docking")
ax.set_ylim(min(cand["cnn_affinity"].min(), ref_dock) - 0.4, ref_dock + 0.5)

ax = axes[1]
scatter(ax, "nn_tanimoto", "Max Tanimoto to train actives",
        "B. Applicability domain vs docking")
ax.set_ylim(min(cand["cnn_affinity"].min(), ref_dock) - 0.4, ref_dock + 0.5)

ax = axes[2]
top = cand.sort_values("rank_mean").head(15).iloc[::-1]
colors = [BLUE if s == "ChEMBL" else PURPLE for s in top["source"]]
y = np.arange(len(top))
ax.barh(y, top["rank_mean"], color=colors, height=0.72)
ax.set_yticks(y)
ax.set_yticklabels(top["name"], fontsize=9)
ax.invert_xaxis()
ax.set_xlabel("Mean rank (lower is better)")
ax.set_title("C. Top 15 by mean rank of three criteria")
ax.grid(alpha=0.25, axis="x", linewidth=0.5)
for yi, v in zip(y, top["rank_mean"]):
    ax.text(v - 0.6, yi, "%.1f" % v, va="center", ha="left", fontsize=8)

fig.tight_layout()
out = FIG / "fig10_final_ranking.png"
fig.savefig(out, dpi=200, bbox_inches="tight")
print("저장: %s" % out)