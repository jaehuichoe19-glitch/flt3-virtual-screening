# -*- coding: utf-8 -*-
"""Validate the single JSON input used by the report-writing skill.

This is deliberately a lightweight preflight check.  It catches omissions before
python-docx runs, so the writing model only has to repair the affected section.
It never reads the large screening CSV files.
"""

import json
import io
import os
import sys


LIMITS = {1: 500, 2: 700, 3: 600, 4: 500, 5: 500,
          6: 500, 7: 700, 8: 400, 9: 200}

FIGURES = {
    "fig01_pchembl_dist.png", "fig02_scaffold_and_split.png",
    "fig03_baseline_val.png", "fig04_val_model_comparison.png",
    "fig05_chemprop_training.png", "fig06_final_test.png",
    "fig07_screening.png", "fig08_reinvent.png", "fig09_domain.png",
    "fig10_final_ranking.png", "fig11_structures.png",
}


def fail(messages):
    for message in messages:
        print("오류: " + message)
    return 1



class _Tee(object):
    """콘솔과 report/_check.txt 양쪽에 쓴다.
    윈도우 PowerShell이 한글을 깨뜨려도 파일은 UTF-8로 온전히 남는다."""

    def __init__(self, stream, path):
        self._stream = stream
        self._fh = None
        try:
            d = os.path.dirname(path)
            if d and not os.path.isdir(d):
                os.makedirs(d)
            self._fh = io.open(path, "w", encoding="utf-8", newline="\n")
        except Exception:
            self._fh = None

    def write(self, text):
        try:
            self._stream.write(text)
        except Exception:
            pass
        if self._fh is not None:
            try:
                self._fh.write(text)
            except Exception:
                pass
        return len(text)

    def flush(self):
        for t in (self._stream, self._fh):
            if t is not None:
                try:
                    t.flush()
                except Exception:
                    pass


def _install_tee(path):
    tee = _Tee(sys.stdout, path)
    sys.stdout = tee
    return tee

def main():
    _install_tee(os.path.join("report", "_check_validate.txt"))
    if len(sys.argv) != 2:
        print("사용법: python validate_report.py report/report_content.json")
        return 2

    path = sys.argv[1]
    try:
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    except (OSError, ValueError) as exc:
        return fail(["JSON을 읽을 수 없음: %s" % exc])

    errors = []
    sections = data.get("sections") if isinstance(data, dict) else None
    if not isinstance(sections, list):
        return fail(["sections 배열이 없다."])

    by_num = {}
    used_figures = []
    table_count = 0
    for section in sections:
        if not isinstance(section, dict):
            errors.append("절 항목이 객체가 아니다.")
            continue
        num = section.get("num")
        if not isinstance(num, int):
            errors.append("절 번호가 정수가 아니다: %r" % num)
        if not isinstance(section.get("title"), str) or not section.get("title", "").strip():
            errors.append("%s절 제목이 비어 있다." % num)
        if num in by_num:
            errors.append("%s절이 중복됐다." % num)
        by_num[num] = section
        blocks = section.get("blocks", [])
        if not isinstance(blocks, list):
            errors.append("%s절 blocks가 배열이 아니다." % num)
            continue
        chars = 0
        for block in blocks:
            if not isinstance(block, dict):
                errors.append("%s절에 잘못된 블록이 있다." % num)
                continue
            kind = block.get("type")
            if kind == "p":
                text = block.get("text")
                if not isinstance(text, str) or not text.strip():
                    errors.append("%s절의 본문 블록이 비어 있다." % num)
                else:
                    chars += len(text)
            elif kind == "figure":
                filename = block.get("file")
                used_figures.append(filename)
                if filename not in FIGURES:
                    errors.append("허용되지 않은 그림 파일: %r" % filename)
                elif not os.path.isfile(os.path.join("experiment", "figures", filename)):
                    errors.append("그림 파일이 실제로 없다: experiment/figures/%s" % filename)
                if not block.get("caption"):
                    errors.append("%s절 그림 캡션이 비어 있다." % num)
                elif "experiment/figures/" not in block.get("caption", ""):
                    errors.append("%s절 그림 캡션에 원본 상대경로가 없다." % num)
            elif kind == "table":
                table_count += 1
                if not block.get("header") or not isinstance(block.get("rows"), list):
                    errors.append("%s절 표의 header/rows가 없다." % num)
                else:
                    header = block.get("header")
                    if not isinstance(header, list) or not all(str(x).strip() for x in header):
                        errors.append("%s절 표의 header가 올바른 배열이 아니다." % num)
                    for row_i, row in enumerate(block.get("rows", []), 1):
                        if not isinstance(row, list) or len(row) != len(header):
                            errors.append("%s절 표 %d행의 열 수가 header와 다르다." % (num, row_i))
                if not block.get("caption"):
                    errors.append("%s절 표 캡션이 비어 있다." % num)
            else:
                errors.append("%s절에 알 수 없는 블록 종류: %r" % (num, kind))
        if num in LIMITS and chars > LIMITS[num]:
            errors.append("%s절 본문이 %d자 초과했다 (%d/%d)." %
                          (num, chars - LIMITS[num], chars, LIMITS[num]))

    if len(sections) != 9:
        errors.append("sections는 정확히 9개여야 한다 (현재 %d개)." % len(sections))
    if [s.get("num") for s in sections if isinstance(s, dict)] != list(range(1, 10)):
        errors.append("sections 순서는 1절부터 9절까지여야 한다.")
    for num in range(1, 10):
        if num not in by_num:
            errors.append("%s절이 없다." % num)
        elif by_num[num].get("limit") != LIMITS[num]:
            errors.append("%s절 limit은 %d이어야 한다." % (num, LIMITS[num]))

    if len(used_figures) != 11 or set(used_figures) != FIGURES:
        missing = sorted(FIGURES - set(used_figures))
        duplicate = sorted(x for x in set(used_figures) if used_figures.count(x) > 1)
        if missing:
            errors.append("누락된 그림: %s" % ", ".join(missing))
        if duplicate:
            errors.append("중복된 그림: %s" % ", ".join(duplicate))
    if table_count != 5:
        errors.append("표는 5개여야 한다 (현재 %d개)." % table_count)

    # These terms make accidental omission of the required limitations visible.
    sec8_text = " ".join(
        b.get("text", "") for b in by_num.get(8, {}).get("blocks", [])
        if isinstance(b, dict) and b.get("type") == "p"
    )
    # 같은 내용을 다르게 쓸 수 있으므로 표현을 하나로 고정하지 않는다.
    required = (
        ("예측 점수는 실험으로 검증된 값이 아니라는 서술",
         ("실험",)),
        ("순위 차이와 검증된 성능 우열의 구분",
         ("순위",)),
        ("실패·결측을 그대로 보고한다는 서술",
         ("결측",)),
        ("최종 후보가 적용 범위 밖이라는 서술",
         ("적용 범위", "적용범위")),
        ("생성 분자 RF 점수가 독립 증거가 아니라는 서술",
         ("독립적인 증거", "독립적 증거", "독립 증거",
          "독립적인 근거", "독립적 근거")),
        ("4XUF가 야생형 구조라는 서술",
         ("4XUF",)),
    )
    for label, alts in required:
        if not any(a in sec8_text for a in alts):
            errors.append("8절에 필수 한계 내용이 없다: %s" % label)

    # 템플릿을 그대로 둔 채 통과하는 일을 막는다.
    for s_ in sections:
        for b in s_.get("blocks", []):
            if not isinstance(b, dict) or b.get("type") != "p":
                continue
            if "TODO" in (b.get("text") or ""):
                errors.append(
                    "%s절에 템플릿 자리표시(TODO)가 남아 있다. "
                    "그 문단을 실제 본문으로 교체한다." % s_.get("num"))
                break

    # 과제 조건: 보고서에 실제 작성 모델명을 명시한다.
    sec9 = " ".join(
        b.get("text", "") for b in by_num.get(9, {}).get("blocks", [])
        if isinstance(b, dict) and b.get("type") == "p"
    )
    if "solar" not in sec9.lower():
        errors.append(
            "9절에 사용 모델명이 없다. 실제로 실행 중인 모델명을 적는다 "
            "(예: 사용 모델: Solar Mini 4.5 (solar-mini-4-5)).")

    # SKILL.md 5-2절. 분량을 줄이는 과정에서 반복해서 소실된 수치들이라
    # 본문·표·캡션 어디에 있든 존재 여부만 기계적으로 확인한다.
    _REQUIRED_NUMBERS = (
        ("재도킹 1위 자세 RMSD", ("1.813",)),
        ("Spearman RF 활성 vs 도킹", ("0.239",)),
        ("Spearman 적용 범위 vs 도킹", ("0.072",)),
        ("Spearman RF 활성 vs 적용 범위", ("0.312",)),
    )
    blob = []
    for s_ in sections:
        for b in s_.get("blocks", []):
            if not isinstance(b, dict):
                continue
            blob.append(b.get("text", "") or "")
            blob.append(b.get("caption", "") or "")
            hdr = b.get("header") or []
            if isinstance(hdr, list):
                blob.extend(str(c) for c in hdr)
            for row in (b.get("rows") or []):
                if isinstance(row, list):
                    blob.extend(str(c) for c in row)
    alltext = " ".join(blob)
    for label, alts in _REQUIRED_NUMBERS:
        if not any(a in alltext for a in alts):
            errors.append(
                "필수 검증 수치가 없다: %s (%s). SKILL.md 5-2절 참조."
                % (label, " 또는 ".join(alts)))

    if errors:
        return fail(errors)

    total = sum(
        len(b.get("text", ""))
        for s in sections for b in s.get("blocks", [])
        if isinstance(b, dict) and b.get("type") == "p"
    )
    print("보고서 입력 검증 통과: 9절, 그림 11개, 표 5개, 본문 %d자" % total)
    return 0


if __name__ == "__main__":
    sys.exit(main())
