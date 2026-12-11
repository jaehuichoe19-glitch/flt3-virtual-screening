# -*- coding: utf-8 -*-
"""
content_io.py — 본문 내용 파일 읽기 (고정 자산)

본문은 절마다 파일 하나로 나눠 쓴다: report/content/sec1.md ~ sec9.md
마크다운이라 따옴표·쉼표·괄호 때문에 깨지지 않는다.

형식
--------------------------------------------------
# 7. 도킹과 최종 후보
limit: 700

본문 문단이다. 빈 줄로 문단을 나눈다.

또 다른 본문 문단이다.

@fig fig10_final_ranking.png
그림 캡션 한 줄.

@table
표 캡션 한 줄.
@widths 2.2 3.4 2.4
| 종합 순위 | 분자 | 출처 |
| 1 | CHEMBL498947 | ChEMBL |
| 2 | G20807 | REINVENT |
--------------------------------------------------

규칙
  - 첫 줄은 "# 절번호. 절제목"
  - 둘째 줄은 "limit: 숫자"
  - 그 뒤는 블록이 나온 순서대로
  - @fig 다음 줄이 캡션
  - @table 다음 줄이 캡션, @widths 는 선택, | 로 시작하는 첫 줄이 표 머리글
  - 그림·표 번호는 쓰지 않는다. 자동으로 붙는다
"""

import io
import os
import re


class ContentError(Exception):
    pass


def _parse_section(path):
    with io.open(path, encoding="utf-8") as fh:
        raw = fh.read()
    lines = raw.split("\n")

    num = None
    title = ""
    limit = 0
    i = 0

    # 머리말
    while i < len(lines):
        s = lines[i].strip()
        i += 1
        if not s:
            continue
        m = re.match(r"^#\s*([0-9]+)\.\s*(.+)$", s)
        if m:
            num = int(m.group(1))
            title = m.group(2).strip()
            continue
        m = re.match(r"^limit\s*:\s*([0-9]+)$", s)
        if m:
            limit = int(m.group(1))
            break
        raise ContentError("%s: 머리말이 잘못됐다. 첫 줄은 '# 번호. 제목', "
                           "둘째 줄은 'limit: 숫자' 여야 한다. 본 줄: %r"
                           % (os.path.basename(path), s))

    if num is None:
        raise ContentError("%s: '# 번호. 제목' 줄이 없다." % os.path.basename(path))
    if not limit:
        raise ContentError("%s: 'limit: 숫자' 줄이 없다." % os.path.basename(path))

    blocks = []
    buf = []

    def flush():
        text = " ".join(x.strip() for x in buf if x.strip()).strip()
        del buf[:]
        if text:
            blocks.append({"type": "p", "text": text})

    while i < len(lines):
        line = lines[i]
        s = line.strip()

        if s.startswith("@fig"):
            flush()
            parts = s.split(None, 1)
            if len(parts) < 2:
                raise ContentError("%s %d행: @fig 뒤에 파일 이름이 없다."
                                   % (os.path.basename(path), i + 1))
            fname = parts[1].strip()
            i += 1
            cap = ""
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines) and not lines[i].strip().startswith("@"):
                cap = lines[i].strip()
                i += 1
            blocks.append({"type": "figure", "file": fname, "caption": cap})
            continue

        if s.startswith("@table"):
            flush()
            i += 1
            cap = ""
            widths = None
            rows = []
            while i < len(lines):
                t = lines[i].strip()
                if t.startswith("@widths"):
                    try:
                        widths = [float(x) for x in t.split()[1:]]
                    except ValueError:
                        raise ContentError("%s %d행: @widths 값이 숫자가 아니다."
                                           % (os.path.basename(path), i + 1))
                    i += 1
                    continue
                if t.startswith("|"):
                    cells = [c.strip() for c in t.strip("|").split("|")]
                    if not all(re.fullmatch(r"[-: ]*", c) for c in cells):
                        rows.append(cells)
                    i += 1
                    continue
                if t.startswith("@") or (not t and rows):
                    break
                if t and not cap:
                    cap = t
                i += 1
            if not rows:
                raise ContentError("%s: @table 에 표 내용(| 로 시작하는 줄)이 없다."
                                   % os.path.basename(path))
            blocks.append({"type": "table", "caption": cap,
                           "header": rows[0], "rows": rows[1:],
                           "widths": widths})
            continue

        if not s:
            flush()
            i += 1
            continue

        buf.append(line)
        i += 1

    flush()
    return {"num": num, "title": title, "limit": limit, "blocks": blocks}


def load_dir(dirpath):
    """report/content/ 안의 sec*.md 를 번호 순으로 읽는다."""
    names = [n for n in os.listdir(dirpath)
             if re.match(r"^sec[0-9]+\.md$", n)]
    if not names:
        raise ContentError("%s 안에 sec1.md ~ sec9.md 가 없다." % dirpath)
    names.sort(key=lambda n: int(re.findall(r"[0-9]+", n)[0]))

    meta_path = os.path.join(dirpath, "title.md")
    title = "FLT3 표적 가상 스크리닝 보고서"
    subtitle = []
    if os.path.exists(meta_path):
        with io.open(meta_path, encoding="utf-8") as fh:
            ls = [l.strip() for l in fh.read().split("\n") if l.strip()]
        if ls:
            title = ls[0].lstrip("# ").strip()
            subtitle = ls[1:]

    sections = [_parse_section(os.path.join(dirpath, n)) for n in names]
    return {"title": title, "subtitle": subtitle, "sections": sections}
