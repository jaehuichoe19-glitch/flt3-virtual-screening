"""
26_admet_generated.py
REINVENT 생성 분자 상위 174개에 ADMET-AI를 직접 돌린다.
생성 분자는 사전계산 CSV에 없으므로 자체 실행이 필요하다.
ChEMBL 라이브러리와 같은 admet_ai 2.0.1을 쓰므로 같은 기준으로 비교 가능.
적용 기준은 11/28 ADMET 필터와 동일(A 고정 / B 백분위).
출력: experiment/05_reinvent/generated_admet.csv , generated_admet_counts.csv
"""
import time
from pathlib import Path

import pandas as pd
from admet_ai import ADMETModel

ROOT = Path(__file__).resolve().parent.parent
IN = ROOT / "experiment" / "05_reinvent" / "reinvent_top_for_admet.csv"
OUT = ROOT / "experiment" / "05_reinvent"

t0 = time.time()
df = pd.read_csv(IN)
print("입력 %d개 / 열: %s" % (len(df), list(df.columns)))
smiles = df["canon_smiles"].tolist()

model = ADMETModel(num_workers=0)
print("모델 적재 완료 (%.1f분)" % ((time.time() - t0) / 60))

preds = model.predict(smiles=smiles)
print("예측 반환 형태: %s" % type(preds))
if isinstance(preds, pd.DataFrame):
    print("예측 열 %d개" % len(preds.columns))
    print("앞 12개 열: %s" % list(preds.columns)[:12])
else:
    raise SystemExit("DataFrame이 아닙니다. 반환 형태 확인 필요: %s" % type(preds))

preds = preds.reset_index(drop=True)
res = pd.concat([df.reset_index(drop=True), preds], axis=1)

NEED = ["hERG", "DILI", "AMES", "QED", "Caco2_Wang", "Solubility_AqSolDB",
        "hERG_drugbank_approved_percentile", "DILI_drugbank_approved_percentile",
        "AMES_drugbank_approved_percentile", "QED_drugbank_approved_percentile"]
missing = [c for c in NEED if c not in res.columns]
if missing:
    raise SystemExit("필요한 열 없음: %s\n사용 가능한 열: %s" % (missing, list(res.columns)))

rows = [("A 고정", "입력", len(res))]
a = res[res["hERG"] < 0.5]
rows.append(("A 고정", "hERG < 0.5", len(a)))
a = a[a["DILI"] < 0.5]
rows.append(("A 고정", "DILI < 0.5", len(a)))
a = a[a["AMES"] < 0.5]
rows.append(("A 고정", "AMES < 0.5", len(a)))
a = a[a["QED"] >= 0.5]
rows.append(("A 고정", "QED >= 0.5", len(a)))
a = a[a["Caco2_Wang"] > -5.5]
rows.append(("A 고정", "Caco2 > -5.5", len(a)))
a = a[a["Solubility_AqSolDB"] > -6.0]
rows.append(("A 고정", "Solubility > -6.0", len(a)))

rows.append(("B 백분위", "입력", len(res)))
b = res[res["hERG_drugbank_approved_percentile"] <= 50]
rows.append(("B 백분위", "hERG pct <= 50", len(b)))
b = b[b["DILI_drugbank_approved_percentile"] <= 50]
rows.append(("B 백분위", "DILI pct <= 50", len(b)))
b = b[b["AMES_drugbank_approved_percentile"] <= 50]
rows.append(("B 백분위", "AMES pct <= 50", len(b)))
b = b[b["QED_drugbank_approved_percentile"] >= 50]
rows.append(("B 백분위", "QED pct >= 50", len(b)))

both = set(a["gen_id"]) & set(b["gen_id"])
rows.append(("A∩B", "두 기준 모두 통과", len(both)))
res["pass_A"] = res["gen_id"].isin(set(a["gen_id"]))
res["pass_B"] = res["gen_id"].isin(set(b["gen_id"]))
res["pass_both"] = res["gen_id"].isin(both)

res.to_csv(OUT / "generated_admet.csv", index=False, encoding="utf-8-sig")
cnt = pd.DataFrame(rows, columns=["기준", "조건", "통과"])
cnt.to_csv(OUT / "generated_admet_counts.csv", index=False, encoding="utf-8-sig")

print("\n%s" % cnt.to_string(index=False))
print("\nADMET 통과(A∩B) %d개 / %d개" % (len(both), len(res)))
if len(both):
    cols = ["gen_id", "Score", "FLT3 RandomForest (raw)", "hERG", "DILI", "AMES", "QED"]
    cols = [c for c in cols if c in res.columns]
    print("\n[통과 분자 상위 10]")
    print(res[res["pass_both"]].head(10)[cols].to_string(index=False))
print("\n완료 %.1f분" % ((time.time() - t0) / 60))