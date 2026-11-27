# -*- coding: utf-8 -*-
"""chemprop 학습 로그(metrics.csv)에서 실제 최적 에포크와 val 곡선을 확인하고 그림 저장."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUNS = {
    "run1 (default)": ("experiment/02_models/chemprop_run", "#c05621", "--"),
    "run2 (tuned)":      ("experiment/02_models/chemprop_run2", "#2b6cb0", "-"),
}
FIG = Path("experiment/figures")
OUT = Path("experiment/02_models")
FIG.mkdir(parents=True, exist_ok=True)

fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.0), dpi=200)
summary = []

for name, (root, color, ls) in RUNS.items():
    cands = sorted(Path(root).rglob("metrics.csv"))
    if not cands:
        print("[%s] metrics.csv 없음 (%s)" % (name, root))
        continue
    m = pd.read_csv(cands[0])
    print("=" * 60)
    print("[%s] %s" % (name, cands[0]))
    print("  행 %d / 열: %s" % (len(m), list(m.columns)))

    ep = next((c for c in ("epoch", "step") if c in m.columns), None)
    prc = [c for c in m.columns if "prc" in c.lower() and "train" not in c.lower()]
    roc = [c for c in m.columns if "roc" in c.lower() and "train" not in c.lower()]
    vl = [c for c in m.columns if "val" in c.lower() and "loss" in c.lower()]
    tl = [c for c in m.columns if "train" in c.lower() and "loss" in c.lower()
          and "step" not in c.lower()]
    print("  epoch축=%s / val prc=%s / val roc=%s / val loss=%s / train loss=%s"
          % (ep, prc, roc, vl, tl))

    row = {"run": name, "n_rows": len(m)}

    if prc and ep:
        d = m[[ep, prc[0]]].dropna()
        if len(d):
            best = d.loc[d[prc[0]].idxmax()]
            row["best_epoch"] = float(best[ep])
            row["best_val_prc"] = round(float(best[prc[0]]), 4)
            row["last_epoch"] = float(d[ep].max())
            print("  >> 실제 최적: epoch %.0f / val PR-AUC %.4f  (마지막 epoch %.0f)"
                  % (best[ep], best[prc[0]], d[ep].max()))
            ax[0].plot(d[ep], d[prc[0]], color=color, ls=ls, lw=2, label=name)
            ax[0].plot([best[ep]], [best[prc[0]]], marker="o", ms=7,
                       color=color, mec="white", mew=1.5, zorder=5)

    if roc and ep:
        d = m[[ep, roc[0]]].dropna()
        if len(d):
            row["best_val_roc"] = round(float(d[roc[0]].max()), 4)

    for cols, axis, style in ((tl, ax[1], (color, ":")), (vl, ax[1], (color, ls))):
        if cols and ep:
            d = m[[ep, cols[0]]].dropna()
            if len(d):
                lab = "%s %s" % (name, "train" if style[1] == ":" else "val")
                axis.plot(d[ep], d[cols[0]], color=style[0], ls=style[1],
                          lw=2 if style[1] != ":" else 1.5, label=lab)
    summary.append(row)

ax[0].axhline(0.5624, color="#9aa5b1", ls=":", lw=1.5, label="random = 0.562")
ax[0].set(xlabel="Epoch", ylabel="Validation PR-AUC", title="Validation PR-AUC (chemprop internal log, batch-averaged)")
ax[1].set(xlabel="Epoch", ylabel="BCE loss", title="Loss")
for a in ax:
    a.grid(alpha=0.25, lw=0.6)
    a.set_axisbelow(True)
    a.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)
    a.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "fig05_chemprop_training.png", bbox_inches="tight")
print("=" * 60)
print("저장:", FIG / "fig05_chemprop_training.png")

if summary:
    t = pd.DataFrame(summary)
    t.to_csv(OUT / "chemprop_run_summary.csv", index=False, encoding="utf-8-sig")
    print()
    print(t.to_string(index=False))


