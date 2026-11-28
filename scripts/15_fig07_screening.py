"""fig07: 스크리닝 결과 (필터 깔때기, 점수 분포, logP-hERG 상충).

3단 구성 이유
- (1) 어느 필터가 실제로 분자를 줄였는지: hERG와 DILI가 결정적임을 보인다.
- (2) 점수 분포와 컷오프 후보들의 위치. val 임계값이 라이브러리에 맞지 않음을 보인다.
- (3) 활성 상위 집단과 최종 shortlist가 logP-hERG 평면에서 서로 다른 영역에
      있음을 보여, 활성 1위가 1,725위까지 밀린 이유를 설명한다.

출력: experiment/figures/fig07_screening.png
      experiment/04_screening/logp_herg_correlation.csv
"""
import os, glob
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(__file__), "..")
LIB = os.path.join(ROOT, "data", "interim", "library_reduced_parts")
OUT = os.path.join(ROOT, "experiment", "04_screening")
FIG = os.path.join(ROOT, "experiment", "figures")
C_ACT, C_FIN = "#DE8F05", "#0173B2"
VAL_THR = 0.4271

parts = sorted(glob.glob(os.path.join(LIB, "*.parquet")))
lib = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
scores = pd.read_parquet(os.path.join(OUT, "library_scores.parquet"))
df = lib.merge(scores, on="chembl_id", how="inner")
print(f"merged {len(df)}")

m = {
    "hERG < 0.5": df["hERG"] < 0.5,
    "DILI < 0.5": df["DILI"] < 0.5,
    "AMES < 0.5": df["AMES"] < 0.5,
    "QED >= 0.5": df["QED"] >= 0.5,
    "Caco2 > -5.5": df["Caco2_Wang"] > -5.5,
    "Solubility > -6.0": df["Solubility_AqSolDB"] > -6.0,
}
pct = ((df["hERG_drugbank_approved_percentile"] <= 50) &
       (df["DILI_drugbank_approved_percentile"] <= 50) &
       (df["AMES_drugbank_approved_percentile"] <= 50) &
       (df["QED_drugbank_approved_percentile"] >= 50))

labels, vals = ["reduced library"], [len(df)]
keep = pd.Series(True, index=df.index)
for k, c in m.items():
    keep = keep & c.fillna(False)
    labels.append(f"+ {k}")
    vals.append(int(keep.sum()))
keep_both = keep & pct.fillna(False)
labels.append("+ percentile criteria")
vals.append(int(keep_both.sum()))

rank_all = df.sort_values(["score", "chembl_id"], ascending=[False, True],
                          kind="mergesort").reset_index(drop=True)
rank_all["rank"] = np.arange(1, len(rank_all) + 1)
final_ids = set(df.loc[keep_both, "chembl_id"])
first_rank = int(rank_all[rank_all["chembl_id"].isin(final_ids)]["rank"].iloc[0])

sub = df[["logP", "hERG"]].dropna()
rho, pv = spearmanr(sub["logP"], sub["hERG"])
pd.DataFrame([{"n": len(sub), "spearman_rho": round(float(rho), 4),
               "p_value": float(pv)}]).to_csv(
    os.path.join(OUT, "logp_herg_correlation.csv"), index=False)
print(f"Spearman logP vs hERG: rho={rho:.4f} (n={len(sub)})")

top_act = rank_all.head(200)
top_fin = (df[keep_both].sort_values(["score", "chembl_id"],
                                     ascending=[False, True],
                                     kind="mergesort").head(200))

fig, ax = plt.subplots(1, 3, figsize=(15.0, 4.4))

ypos = np.arange(len(labels))[::-1]
bars = ax[0].barh(ypos, vals, color="#9DC3DE", edgecolor="white", height=0.68)
bars[0].set_color("#c9c9c9")
bars[-1].set_color(C_FIN)
ax[0].set_yticks(ypos); ax[0].set_yticklabels(labels, fontsize=8.5)
ax[0].set_xscale("log"); ax[0].set_xlim(1e3, 2e6)
ax[0].set_xlabel("molecules remaining (log scale)")
ax[0].set_title("ADMET filter funnel", fontsize=10)
for y, v in zip(ypos, vals):
    ax[0].text(v * 1.18, y, f"{v:,}", va="center", fontsize=8)

s = df["score"].to_numpy()
ax[1].hist(s, bins=np.linspace(0, 1, 101), color="#9DC3DE",
           edgecolor="none")
ax[1].set_yscale("log")
for x, lab, col in [(VAL_THR, f"val threshold {VAL_THR}", "#b03a3a"),
                    (0.7, "0.7", "#6a6a6a"), (0.9, "0.9", "#6a6a6a")]:
    ax[1].axvline(x, ls="--", lw=1.1, color=col)
    ax[1].text(x + 0.012, ax[1].get_ylim()[1] * 0.25, lab, rotation=90,
               fontsize=7.5, color=col, va="top")
ax[1].set_xlabel("predicted activity score")
ax[1].set_ylabel("molecules (log scale)")
ax[1].set_title("Score distribution of 823,135 molecules", fontsize=10)

hb = ax[2].hexbin(df["logP"], df["hERG"], gridsize=55, bins="log",
                  cmap="Greys", mincnt=1, linewidths=0)
ax[2].scatter(top_act["logP"], top_act["hERG"], s=20, color=C_ACT,
              edgecolor="white", linewidth=0.5, zorder=3,
              label="top 200 by activity")
ax[2].scatter(top_fin["logP"], top_fin["hERG"], s=20, color=C_FIN,
              edgecolor="white", linewidth=0.5, zorder=4,
              label="top 200 after ADMET filter")
ax[2].axhline(0.5, ls="--", lw=1.0, color="#b03a3a")
ax[2].text(-3.8, 0.52, "hERG cutoff 0.5", fontsize=7.5, color="#b03a3a")
ax[2].set_xlim(-4, 9); ax[2].set_ylim(-0.02, 1.02)
ax[2].set_xlabel("logP"); ax[2].set_ylabel("hERG blocker probability")
ax[2].set_title(f"Activity hits sit in the hERG-risk zone "
                f"(Spearman {rho:.2f})", fontsize=10)
ax[2].legend(fontsize=7, loc="upper left", frameon=True, framealpha=0.9, borderpad=0.35, labelspacing=0.3, handletextpad=0.4,
             edgecolor="#dddddd")
cb = fig.colorbar(hb, ax=ax[2], pad=0.02)
cb.set_label("molecules per bin", fontsize=8)
cb.ax.tick_params(labelsize=7)

for a in ax:
    a.grid(alpha=0.22, lw=0.6)
    a.set_axisbelow(True)
    for side in ["top", "right"]:
        a.spines[side].set_visible(False)

fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig07_screening.png"), dpi=200)
print(f"highest-activity molecule passing all criteria: rank {first_rank}")
print("saved fig07_screening.png")