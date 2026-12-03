"""
27_admet_generated_all.py
생성 분자 고유 31,215개 전량에 ADMET-AI를 돌린다.
어제(12/02) 상위 174개만 돌린 것은 목표 함수 점수 기준 선별이라 편향이 있었다.
목표 함수에 흡수 항목이 없었으므로 ADMET 통과 분자가 점수 상위에 있을 이유가 없다.
기준은 11/28 ChEMBL 필터와 동일(A 고정 / B 백분위).
※ 윈도우 자식 프로세스 문제를 피하려고 num_workers=0 + __main__ 가드.
출력: experiment/05_reinvent/generated_admet_all.csv , generated_admet_all_counts.csv
"""
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
IN = ROOT / "experiment" / "05_reinvent" / "generated_domain.csv"
OUT = ROOT / "experiment" / "05_reinvent"


def main():
    from admet_ai import ADMETModel

    t0 = time.time()
    df = pd.read_csv(IN)
    print("입력 %d개 / 열: %s" % (len(df), list(df.columns)))
    if "canon_smiles" not in df.columns:
        raise SystemExit("'canon_smiles' 열이 없습니다.")
    df = df.reset_index(drop=True)
    df.insert(0, "gen_id", ["G%05d" % (i + 1) for i in range(len(df))])

    model = ADMETModel(num_workers=0)
    print("모델 적재 완료 (%.1f분)" % ((time.time() - t0) / 60))

    preds = model.predict(smiles=df["canon_smiles"].tolist())
    if not isinstance(preds, pd.DataFrame):
        raise SystemExit("DataFrame이 아닙니다: %s" % type(preds))
    print("예측 완료 %d행 × %d열 (%.1f분)" % (len(preds), len(preds.columns),
                                             (time.time() - t0) / 60))
    if len(preds) != len(df):
        raise SystemExit("행 수 불일치: 입력 %d vs 예측 %d" % (len(df), len(preds)))

    res = pd.concat([df, preds.reset_index(drop=True)], axis=1)

    need = ["hERG", "DILI", "AMES", "QED", "Caco2_Wang", "Solubility_AqSolDB",
            "hERG_drugbank_approved_percentile", "DILI_drugbank_approved_percentile",
            "AMES_drugbank_approved_percentile", "QED_drugbank_approved_percentile"]
    missing = [c for c in need if c not in res.columns]
    if missing:
        raise SystemExit("필요한 열 없음: %s" % missing)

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

    res.to_csv(OUT / "generated_admet_all.csv", index=False, encoding="utf-8-sig")
    cnt = pd.DataFrame(rows, columns=["기준", "조건", "통과"])
    cnt.to_csv(OUT / "generated_admet_all_counts.csv", index=False, encoding="utf-8-sig")

    print("\n%s" % cnt.to_string(index=False))
    print("\nA 통과 %d / B 통과 %d / A∩B %d  (전체 %d)"
          % (res["pass_A"].sum(), res["pass_B"].sum(), len(both), len(res)))

    if len(both):
        p = res[res["pass_both"]].copy()
        print("\n[A∩B 통과 분자 — 적용 범위 분포]")
        q = p["nn_tanimoto_to_train_active"]
        print("  중앙값 %.3f / 95%% %.3f / 최대 %.3f / 0.35 이상 %d개"
              % (q.median(), q.quantile(0.95), q.max(), (q >= 0.35).sum()))
        print("  logP 중앙값 %.2f" % p["logp"].median())
        cols = [c for c in ["gen_id", "nn_tanimoto_to_train_active", "logp",
                            "hERG", "DILI", "AMES", "QED"] if c in p.columns]
        print("\n[적용 범위 상위 10]")
        print(p.sort_values("nn_tanimoto_to_train_active", ascending=False)
                .head(10)[cols].to_string(index=False))
    print("\n완료 %.1f분" % ((time.time() - t0) / 60))


if __name__ == "__main__":
    main()