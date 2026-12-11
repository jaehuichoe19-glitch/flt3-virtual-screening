# -*- coding: utf-8 -*-
"""
verify.py — experiment/ 검산 (고정 자산)

SKILL.md 1절의 검산 규칙을 전부 수행한다. 작성 모델은 CSV를 직접 읽지 말고
이 스크립트를 실행한 뒤 출력을 그대로 보고하면 된다.

    python skill/screening-report/verify.py

generated_admet_all.csv는 31,215행 x 108열이라 통째로 읽으면 안 된다.
이 스크립트는 한 줄씩 흘려 읽으며 센다.

하나라도 어긋나면 종료 코드 1을 반환한다. 그 경우 보고서를 쓰지 않는다.
"""

import csv
import io
import json
import os
import sys

EXP = "experiment"


def _rows(path):
    with io.open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.reader(fh))


def _data_rows(path):
    """헤더를 뺀 데이터 행 수."""
    n = 0
    with io.open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh)
        next(reader, None)
        for row in reader:
            if any(c.strip() for c in row):
                n += 1
    return n


def _counts_lookup():
    out = {}
    for row in _rows(os.path.join(EXP, "counts.csv"))[1:]:
        if len(row) >= 3 and row[0].strip():
            out[(row[0].strip(), row[1].strip())] = row[2].strip()
    return out


def _pass_both_count():
    path = os.path.join(EXP, "05_reinvent", "generated_admet_all.csv")
    with io.open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        try:
            idx = header.index("pass_both")
        except ValueError:
            return None, 0
        n = 0
        total = 0
        for row in reader:
            if len(row) <= idx:
                continue
            total += 1
            v = row[idx].strip().lower()
            if v in ("true", "1", "yes", "t"):
                n += 1
    return n, total


def main():
    results = []   # (항목, 기대, 실제, 통과)

    def check(label, expected, actual):
        results.append((label, expected, actual, str(expected) == str(actual)))

    # 1. 파일별 행 수
    check("counts.csv 데이터 행", 23, _data_rows(os.path.join(EXP, "counts.csv")))
    audit_rows = _rows(os.path.join(EXP, "audit.csv"))
    check("audit.csv 데이터 행", 82, len(audit_rows) - 1)
    check("endpoint_metadata.csv endpoint", 13,
          _data_rows(os.path.join(EXP, "endpoint_metadata.csv")))
    check("failures.csv 항목", 8, _data_rows(os.path.join(EXP, "failures.csv")))

    # 2. run_metadata.json
    meta_ok = os.path.exists(os.path.join(EXP, "run_metadata.json"))
    if meta_ok:
        with io.open(os.path.join(EXP, "run_metadata.json"), encoding="utf-8") as fh:
            meta = json.load(fh)
        check("run_metadata.json 키 수 > 0", True, len(meta) > 0)
    else:
        check("run_metadata.json 존재", True, False)

    counts = _counts_lookup()

    # 3. 대조 검사 — 도킹 81
    header = audit_rows[0]
    name_i = header.index("name") if "name" in header else 1
    audit_wo_ref = sum(1 for r in audit_rows[1:]
                       if len(r) > name_i and r[name_i].strip() != "REF_AC220")
    dock_n = counts.get(("6단계 도킹", "도킹 수행 분자"))
    check("counts 도킹 수행 분자 = audit(기준물질 제외)",
          dock_n, audit_wo_ref)

    # 4. 대조 검사 — ADMET A∩B 4,689
    short_n = _data_rows(os.path.join(EXP, "04_screening", "shortlist_both_full.csv"))
    admet_n = counts.get(("4단계 ADMET", "A 교집합 B"))
    check("counts ADMET A∩B = shortlist_both_full 행", admet_n, short_n)

    # 5. 대조 검사 — 생성 A∩B 1,194
    pass_both, gen_total = _pass_both_count()
    gen_n = counts.get(("5단계 생성", "ADMET A 교집합 B"))
    check("counts 생성 A∩B = generated_admet_all pass_both", gen_n, pass_both)

    # 6. 최종 후보 상위 3개
    fin = _rows(os.path.join(EXP, "06_docking", "final_candidates.csv"))
    fh_header = fin[0]
    ni = fh_header.index("name") if "name" in fh_header else 1
    top3 = [r[ni] for r in fin[1:4] if len(r) > ni]

    # 출력
    print("")
    print("=" * 62)
    print("experiment/ 검산")
    print("=" * 62)
    width = max(len(r[0]) for r in results)
    for label, expected, actual, ok in results:
        print("%-*s  기대 %-8s 실제 %-8s %s"
              % (width, label, expected, actual, "OK" if ok else "불일치"))
    print("-" * 62)
    print("생성 분자 전체 행: %s (pass_both 참 %s)" % (gen_total, pass_both))
    print("최종 후보 상위 3: %s" % ", ".join(top3))
    print("")

    failed = [r for r in results if not r[3]]
    if failed:
        print("검산 실패. 보고서를 쓰지 말고 아래 항목을 보고한다:")
        for label, expected, actual, _ in failed:
            print("  - %s (기대 %s / 실제 %s)" % (label, expected, actual))
        return 1
    print("검산 통과. 보고서 작성으로 진행한다.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
