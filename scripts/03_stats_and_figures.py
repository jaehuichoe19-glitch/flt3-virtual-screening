"""3단계 - step1 산출물 점검: 제외/실패 분리, 기준 약물 확인, 통계 그림.
출력: experiment/01_chembl/excluded_step1.csv, failures_step1.csv(실제 실패만),
      reference_drugs.csv, figures/fig01_pchembl_dist.png,
      figures/fig02_scaffold_and_split.png
"""
import os, json
import pandas as pd, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = os.path.join(os.path.dirname(__file__), "..", "experiment", "01_chembl")
F = os.path.join(os.path.dirname(__file__), "..", "experiment", "figures")
os.makedirs(F, exist_ok=True)

# --- 제외(필터) 와 실패(계산 불가) 분리 ---
fa = pd.read_csv(os.path.join(D, "failures_step1.csv"))
real = fa[fa["stage"].isin(["step1_rdkit", "step1_scaffold"])]
excl = fa[fa["stage"] == "step1_filter"]
excl.to_csv(os.path.join(D, "excluded_step1.csv"), index=False)
real.to_csv(os.path.join(D, "failures_step1.csv"), index=False)
excl_summary = excl["reason"].value_counts().rename_axis("reason").reset_index(name="n")
excl_summary.to_csv(os.path.join(D, "excluded_step1_summary.csv"), index=False)

cur = pd.read_csv(os.path.join(D, "flt3_curated.csv"))

# --- 기준 약물 4종이 데이터에 있는지 ---
REF = {"Gilteritinib": "CHEMBL3545311", "Quizartinib": "CHEMBL576982",
       "Sorafenib": "CHEMBL1336", "Sunitinib": "CHEMBL535"}
rows = []
for name, cid in REF.items():
    hit = cur[cur["molecule_chembl_id"] == cid]
    rows.append({"drug": name, "chembl_id": cid, "in_dataset": len(hit) > 0,
                 "pchembl_median": float(hit["pchembl_median"].iloc[0]) if len(hit) else None,
                 "label": int(hit["label"].iloc[0]) if len(hit) else None,
                 "split": hit["split"].iloc[0] if len(hit) else None})
ref = pd.DataFrame(rows)
ref.to_csv(os.path.join(D, "reference_drugs.csv"), index=False)

# --- 그림 1: pChEMBL 분포 + 측정 재현성 ---
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].hist(cur["pchembl_median"], bins=40, color="#4C72B0", edgecolor="white")
ax[0].axvline(7.0, color="#C44E52", ls="--", lw=1.5, label="active cut = 7.0")
ax[0].set_xlabel("pChEMBL (median per molecule)"); ax[0].set_ylabel("molecules")
ax[0].set_title(f"FLT3 pChEMBL distribution (n={len(cur)})"); ax[0].legend(fontsize=8)
sp = cur[cur["n_measurements"] > 1]["pchembl_spread"]
ax[1].hist(sp, bins=30, color="#55A868", edgecolor="white")
ax[1].axvline(1.0, color="#C44E52", ls="--", lw=1.5, label="1 log unit")
ax[1].set_xlabel("pChEMBL max - min (same molecule)"); ax[1].set_ylabel("molecules")
ax[1].set_title(f"Measurement spread (n={len(sp)} with >1 assay)"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(F, "fig01_pchembl_dist.png"), dpi=200)

# --- 그림 2: scaffold 크기 분포 + split 구성 ---
g = cur.groupby("murcko_scaffold").size().sort_values(ascending=False)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].bar(range(1, 21), g.head(20).values, color="#8172B2")
ax[0].set_xlabel("top-20 Murcko scaffold (rank)"); ax[0].set_ylabel("molecules")
ax[0].set_title(f"Scaffold sizes (total {len(g)} scaffolds)")
ax[0].set_xticks(range(1, 21, 2))
sp_tab = cur.pivot_table(index="split", columns="label", values="molecule_chembl_id",
                         aggfunc="count").reindex(["train", "val", "test"])
b = ax[1].bar(sp_tab.index, sp_tab[0], color="#CCCCCC", label="inactive")
ax[1].bar(sp_tab.index, sp_tab[1], bottom=sp_tab[0], color="#4C72B0", label="active")
for i, s in enumerate(sp_tab.index):
    tot = int(sp_tab.loc[s].sum())
    ax[1].text(i, tot + 40, f"{tot}\n{sp_tab.loc[s,1]/tot:.0%} act",
               ha="center", fontsize=8)
ax[1].set_ylabel("molecules"); ax[1].set_title("Scaffold split (no shared scaffold)")
ax[1].legend(fontsize=8); ax[1].set_ylim(0, sp_tab.sum(axis=1).max() * 1.25)
fig.tight_layout(); fig.savefig(os.path.join(F, "fig02_scaffold_and_split.png"), dpi=200)

print("== 제외 사유 ==");  print(excl_summary.to_string(index=False))
print("\n== 실제 계산 실패 ==", len(real))
print("\n== 기준 약물 ==");  print(ref.to_string(index=False))
print("\n== scaffold ==")
print(f"singleton scaffold: {(g==1).sum()} / {len(g)}  최대 그룹: {g.iloc[0]}개")
