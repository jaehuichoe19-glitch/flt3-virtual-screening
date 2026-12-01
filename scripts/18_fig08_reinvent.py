
"""
18_fig08_reinvent.py  (v2 — 2026-12-01 재작성)
fig08 — REINVENT4 강화학습 결과 (3단 구성)
A: 스텝별 종합 점수   B: 스텝별 FLT3 RF 점수   C: ChEMBL 290만 전량 대조 신규성
※ v1의 "초기 vs 후기 logP" 패널은 제거했다. SlogP 항이 선택압으로 작동하지
   않았음이 확인되어(생성 분자 61.7%가 변환 만점 구간) 전제가 성립하지 않는다.
   logP·적용 범위는 fig09에서 별도로 다룬다.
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

C_SCORE, C_RF, C_STEP, C_SMI = "Score", "FLT3 RandomForest (raw)", "step", "SMILES"
BLUE, ORANGE, GREEN = "#0173B2", "#DE8F05", "#029E73"
WIN = 10

gen = pd.read_csv(RL)
keep = [bool(isinstance(s, str) and s and Chem.MolFromSmiles(s) is not None) for s in gen[C_SMI]]
v = gen[keep].copy()
print("유효 분자 %d / %d" % (len(v), len(gen)))

with open(NOV, encoding="utf-8") as f:
    nov = json.load(f)

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10})
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))


def band(ax, col, color, ylab):
    q = v.groupby(C_STEP)[col].quantile([0.25, 0.5, 0.75]).unstack()
    q.columns = ["q25", "q50", "q75"]
    s = q.rolling(WIN, min_periods=1).mean()
    ax.fill_between(s.index, s["q25"], s["q75"], color=color, alpha=0.22,
                    linewidth=0, label="IQR (25-75%)")
    ax.plot(s.index, s["q50"], color=color, linewidth=1.8, label="median")
    ax.set_xlabel("RL step")
    ax.set_ylabel(ylab)
    ax.set_xlim(1, int(v[C_STEP].max()))
    ax.grid(alpha=0.25, linewidth=0.5)
    ax.legend(frameon=False, loc="lower right", fontsize=9)
    return s


ax = axes[0]
s1 = band(ax, C_SCORE, BLUE, "Total objective score")
ax.set_title("A. Objective score over 500 RL steps")
ax.annotate("%.2f" % s1["q50"].iloc[0], xy=(1, s1["q50"].iloc[0]),
            xytext=(14, 8), textcoords="offset points", color=BLUE, fontsize=9)
ax.annotate("%.2f" % s1["q50"].iloc[-1], xy=(s1.index[-1], s1["q50"].iloc[-1]),
            xytext=(-38, -16), textcoords="offset points", color=BLUE, fontsize=9)

ax = axes[1]
s2 = band(ax, C_RF, GREEN, "FLT3 RandomForest probability")
ax.set_title("B. Predicted FLT3 activity (test ROC-AUC 0.863 model)")
ax.annotate("%.2f" % s2["q50"].iloc[-1], xy=(s2.index[-1], s2["q50"].iloc[-1]),
            xytext=(-38, -16), textcoords="offset points", color=GREEN, fontsize=9)

ax = axes[2]
labels = ["Unique\nSMILES", "Murcko\nscaffolds"]
tot = [nov["gen_unique_smiles"], nov["gen_unique_scaffolds"]]
ovl = [nov["overlap_smiles"], nov["overlap_scaffolds"]]
newv = [t - o for t, o in zip(tot, ovl)]
x = np.arange(2)
ax.bar(x, newv, 0.5, color=BLUE, label="not in ChEMBL_37")
ax.bar(x, ovl, 0.5, bottom=newv, color=ORANGE, label="also in ChEMBL_37")
for i in range(2):
    ax.text(i, tot[i] * 1.02, "%.1f%% new\n%d / %d" % (100 * newv[i] / tot[i], newv[i], tot[i]),
            ha="center", va="bottom", fontsize=9)
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylabel("Count")
ax.set_ylim(0, max(tot) * 1.28)
ax.set_title("C. Novelty vs full ChEMBL_37 (2,897,819)")
ax.legend(frameon=False, fontsize=9, loc="upper right")
ax.grid(alpha=0.25, axis="y", linewidth=0.5)

fig.tight_layout()
out = FIGDIR / "fig08_reinvent.png"
fig.savefig(out, dpi=200, bbox_inches="tight")
print("저장: %s" % out)
print("A 중앙값 %.4f -> %.4f / B 중앙값 %.4f -> %.4f"
      % (s1["q50"].iloc[0], s1["q50"].iloc[-1], s2["q50"].iloc[0], s2["q50"].iloc[-1]))
