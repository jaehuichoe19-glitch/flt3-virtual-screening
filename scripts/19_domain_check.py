"""
19_domain_check.py
RF 모델의 적용 범위(applicability domain) 점검.
세 집단의 logP·분자량을 RDKit으로 동일하게 재계산하고,
생성 분자·shortlist가 학습 활성 분자와 얼마나 닮았는지(최근접 Tanimoto)를 구한다.
출력: experiment/05_reinvent/ 아래 CSV 3개
"""
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
SPLIT = ROOT / "experiment" / "01_chembl" / "flt3_split.csv"
RL = ROOT / "experiment" / "05_reinvent" / "rl_1.csv"
SHORT = ROOT / "experiment" / "04_screening" / "shortlist_both.csv"
OUT = ROOT / "experiment" / "05_reinvent"

MFPGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
t0 = time.time()


def prep(smiles_list):
    """유효 분자만 남기고 canonical SMILES, logP, MW, Morgan FP를 함께 반환."""
    out = []
    for s in smiles_list:
        if not isinstance(s, str) or not s:
            continue
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        out.append((Chem.MolToSmiles(m),
                    Crippen.MolLogP(m),
                    Descriptors.MolWt(m),
                    MFPGEN.GetFingerprint(m)))
    return out


sp = pd.read_csv(SPLIT)
for c in ("canonical_smiles", "label", "split"):
    if c not in sp.columns:
        raise SystemExit("flt3_split.csv에 '%s' 열 없음: %s" % (c, list(sp.columns)))
print("label 분포:\n%s" % sp["label"].value_counts().sort_index().to_string())
print("split 분포:\n%s" % sp["split"].value_counts().to_string())

train = sp[sp["split"] == "train"]
tr_act = prep(train[train["label"] == 1]["canonical_smiles"])
tr_ina = prep(train[train["label"] == 0]["canonical_smiles"])
print("학습 활성 %d / 학습 비활성 %d  (%.1f분)" % (len(tr_act), len(tr_ina), (time.time() - t0) / 60))

rl = pd.read_csv(RL)
gen_rows = prep(rl["SMILES"])
seen = set()
gen = []
for r in gen_rows:
    if r[0] not in seen:
        seen.add(r[0])
        gen.append(r)
print("생성 분자 고유 %d개  (%.1f분)" % (len(gen), (time.time() - t0) / 60))

sh = pd.read_csv(SHORT)
if "smiles" not in sh.columns:
    raise SystemExit("shortlist_both.csv에 'smiles' 열 없음: %s" % list(sh.columns))
shortlist = prep(sh["smiles"])
print("shortlist %d개  (%.1f분)" % (len(shortlist), (time.time() - t0) / 60))

# --- 1. logP / MW 분위수 표 ----------------------------------------
groups = {
    "train_active": tr_act,
    "train_inactive": tr_ina,
    "generated_unique": gen,
    "shortlist_both": shortlist,
}
qs = [0.05, 0.25, 0.50, 0.75, 0.95]
rows = []
for name, data in groups.items():
    lp = np.array([d[1] for d in data])
    mw = np.array([d[2] for d in data])
    row = {"group": name, "n": len(data)}
    for prop, arr in (("logp", lp), ("mw", mw)):
        row["%s_min" % prop] = arr.min()
        for q in qs:
            row["%s_q%02d" % (prop, int(q * 100))] = np.quantile(arr, q)
        row["%s_max" % prop] = arr.max()
        row["%s_mean" % prop] = arr.mean()
    rows.append(row)
tab = pd.DataFrame(rows)
tab.to_csv(OUT / "domain_logp_mw.csv", index=False, encoding="utf-8-sig")
print("\nlogP 중앙값 — %s" % tab.set_index("group")["logp_q50"].round(3).to_dict())
print("MW 중앙값   — %s" % tab.set_index("group")["mw_q50"].round(1).to_dict())

# 학습 활성의 5~95% logP 구간 안에 들어가는 비율
lo = float(tab.loc[tab["group"] == "train_active", "logp_q05"].iloc[0])
hi = float(tab.loc[tab["group"] == "train_active", "logp_q95"].iloc[0])
inside = {}
for name, data in groups.items():
    lp = np.array([d[1] for d in data])
    inside[name] = float(((lp >= lo) & (lp <= hi)).mean())
print("학습 활성 logP 구간 [%.2f, %.2f] 안에 드는 비율: %s"
      % (lo, hi, {k: round(v, 3) for k, v in inside.items()}))

# --- 2. 학습 활성과의 최근접 Tanimoto -------------------------------
ref = [d[3] for d in tr_act]


def nn_sim(data, tag):
    vals = np.empty(len(data))
    for i, d in enumerate(data):
        vals[i] = max(DataStructs.BulkTanimotoSimilarity(d[3], ref))
        if (i + 1) % 5000 == 0:
            print("  %s %d/%d  (%.1f분)" % (tag, i + 1, len(data), (time.time() - t0) / 60))
    return vals


nn = {}
nn["generated_unique"] = nn_sim(gen, "generated")
nn["shortlist_both"] = nn_sim(shortlist, "shortlist")
nn["train_inactive"] = nn_sim(tr_ina, "train_inactive")

rows = []
for name, vals in nn.items():
    row = {"group": name, "n": len(vals), "mean": vals.mean(), "max": vals.max()}
    for q in [0.05, 0.25, 0.50, 0.75, 0.95]:
        row["q%02d" % int(q * 100)] = np.quantile(vals, q)
    row["frac_below_0.3"] = float((vals < 0.3).mean())
    row["frac_below_0.4"] = float((vals < 0.4).mean())
    rows.append(row)
nntab = pd.DataFrame(rows)
nntab.to_csv(OUT / "domain_nn_tanimoto.csv", index=False, encoding="utf-8-sig")

pd.DataFrame({
    "canon_smiles": [d[0] for d in gen],
    "logp": [d[1] for d in gen],
    "mw": [d[2] for d in gen],
    "nn_tanimoto_to_train_active": nn["generated_unique"],
}).to_csv(OUT / "generated_domain.csv", index=False, encoding="utf-8-sig")

print("\n최근접 Tanimoto (학습 활성 기준)")
print(nntab[["group", "n", "q05", "q50", "q95", "frac_below_0.3"]].to_string(index=False))
print("\n완료 %.1f분" % ((time.time() - t0) / 60))