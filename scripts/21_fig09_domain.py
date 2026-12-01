"""
21_fig09_domain.py
fig09 — RF 모델의 적용 범위(applicability domain) (3단 구성)
A: 네 집단의 logP 분포   B: 학습 활성과의 최근접 Tanimoto 분포   C: 세 기준 깔때기
logP는 출처가 다른 열을 섞지 않도록 전 집단을 RDKit Crippen으로 재계산한다.
축/범례는 영문.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
SPLIT = ROOT / "experiment" / "01_chembl" / "flt3_split.csv"
SHORT = ROOT / "experiment" / "04_screening" / "shortlist_both_full.csv"
GEN = ROOT / "experiment" / "05_reinvent" / "generated_domain.csv"
CNT = ROOT / "experiment" / "04_screening" / "shortlist_domain_counts.csv"
FIGDIR = ROOT / "experiment" / "figures"

MFPGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
BLUE, ORANGE, GREEN, PURPLE = "#0173B2", "#DE8F05", "#029E73", "#CC78BC"


def logp_fp(smiles_list):
    lp, fps = [], []
    for s in smiles_list:
        if not isinstance(s, str) or not s:
            continue
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        lp.append(Crippen.MolLogP(m))
        fps.append(MFPGEN.GetFingerprint(m))
    return np.array(lp), fps


sp = pd.read_csv(SPLIT)
tr = sp[sp["split"] == "train"]
lp_act, fp_act = logp_fp(tr[tr["label"] == 1]["canonical_smiles"])
lp_ina, fp_ina = logp_fp(tr[tr["label"] == 0]["canonical_smiles"])
print("학습 활성 %d / 비활성 %d" % (len(lp_act), len(lp_ina)))

sh = pd.read_csv(SHORT)
lp_sh, fp_sh = logp_fp(sh["smiles"])
nn_sh = sh["nn_tanimoto_to_train_active"].dropna().values
print("shortlist %d (nn 열 %d개)" % (len(lp_sh), len(nn_sh)))

gd = pd.read_csv(GEN)
lp_gen = gd["logp"].values
nn_gen = gd["nn_tanimoto_to_train_active"].dropna().values
print("생성 분자 %d" % len(lp_gen))

nn_ina = np.array([max(DataStructs.BulkTanimotoSimilarity(f, fp_act)) for f in fp_ina])

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10})
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4))

# --- A. logP 분포 ----------------------------------------------------
ax = axes[0]
data = [lp_act, lp_ina, lp_sh, lp_gen]
names = ["Train\nactive", "Train\ninactive", "Shortlist\n(A∩B)", "REINVENT\ngenerated"]
colors = [GREEN, "#999999", BLUE, PURPLE]
bp = ax.boxplot(data, tick_labels=names, showfliers=False, widths=0.55, patch_artist=True,
                medianprops=dict(color="black", linewidth=1.4))
for patch, c in zip(bp["boxes"], colors):
    patch.set_facecolor(c)
    patch.set_alpha(0.65)
    patch.set_edgecolor(c)
for i, d in enumerate(data):
    ax.text(i + 1 + 0.33, np.median(d), "%.2f" % np.median(d), va="center", ha="left", fontsize=9, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.7", lw=0.5))
ax.axhline(0, color="grey", linewidth=0.6, linestyle=":"); ax.set_xlim(0.5, 4.95)
ax.set_ylabel("RDKit Crippen logP")
ax.set_title("A. logP: candidates sit far from known inhibitors")
ax.grid(alpha=0.25, axis="y", linewidth=0.5)

# --- B. 최근접 Tanimoto 분포 ----------------------------------------
ax = axes[1]
bins = np.linspace(0, 1, 41)
ax.hist(nn_ina, bins=bins, density=True, color="#999999", alpha=0.65,
        label="Train inactive (n=%d)" % len(nn_ina))
ax.hist(nn_sh, bins=bins, density=True, color=BLUE, alpha=0.65,
        label="Shortlist A∩B (n=%d)" % len(nn_sh))
ax.hist(nn_gen, bins=bins, density=True, color=PURPLE, alpha=0.55,
        label="Generated (n=%d)" % len(nn_gen))
ax.axvline(0.35, color="black", linewidth=1.0, linestyle="--")
ax.text(0.355, ax.get_ylim()[1] * 0.96, "0.35", fontsize=9, va="top")
ax.set_xlabel("Max Tanimoto to train actives (Morgan r=2, 2048)")
ax.set_ylabel("Density")
ax.set_xlim(0, 1)
ax.set_title("B. Similarity to the model's training actives")
ax.legend(frameon=False, fontsize=9, loc="upper right")
ax.grid(alpha=0.25, linewidth=0.5)

# --- C. 세 기준 깔때기 ------------------------------------------------
ax = axes[2]
cnt = pd.read_csv(CNT).set_index("nn_threshold")["n"]
stages = ["Reduced\nlibrary", "ADMET\nA∩B", "nn >=\n0.25", "nn >=\n0.30", "nn >=\n0.35", "nn >=\n0.40"]
vals = [823135, len(sh), int(cnt.loc[0.25]), int(cnt.loc[0.30]),
        int(cnt.loc[0.35]), int(cnt.loc[0.40])]
bars = ax.bar(np.arange(len(vals)), vals, 0.6,
              color=[BLUE, BLUE, GREEN, GREEN, ORANGE, ORANGE])
ax.set_yscale("log")
ax.set_ylim(1, max(vals) * 12)
for b, v in zip(bars, vals):
    ax.text(b.get_x() + b.get_width() / 2, v * 1.35, format(v, ","),
            ha="center", va="bottom", fontsize=9)
ax.set_xticks(np.arange(len(vals)))
ax.set_xticklabels(stages, fontsize=9)
ax.set_ylabel("Compounds (log scale)")
ax.set_title("C. Activity + safety + applicability domain")
ax.grid(alpha=0.25, axis="y", linewidth=0.5)

fig.tight_layout()
out = FIGDIR / "fig09_domain.png"
fig.savefig(out, dpi=200, bbox_inches="tight")
print("저장: %s" % out)
print("logP 중앙값: 활성 %.2f / 비활성 %.2f / shortlist %.2f / 생성 %.2f"
      % (np.median(lp_act), np.median(lp_ina), np.median(lp_sh), np.median(lp_gen)))
print("nn 중앙값: 비활성 %.3f / shortlist %.3f / 생성 %.3f"
      % (np.median(nn_ina), np.median(nn_sh), np.median(nn_gen)))