# -*- coding: utf-8 -*-
"""
build_report.py — FLT3 가상 스크리닝 보고서 레이아웃 엔진 (고정 자산)

이 파일은 스킬의 고정 자산이다. 보고서를 생성할 때 **다시 작성하지 않는다.**
Solar Pro 4 가 하는 일은 본문 내용을 담은 JSON 파일 하나를 쓰고 이 스크립트를
실행하는 것뿐이다.

사용법
    python skill/screening-report/build_report.py report/report_content.json
    python skill/screening-report/build_report.py <content.json> <출력.docx>   # 출력 경로 지정

입력 JSON 구조
{
  "title": "FLT3 표적 가상 스크리닝 보고서",
  "subtitle": ["부제 1행", "부제 2행"],
  "sections": [
    {
      "num": 1,
      "title": "서론 — 질병과 타겟 선정",
      "limit": 500,
      "blocks": [
        {"type": "p", "text": "본문 문단."},
        {"type": "figure", "file": "fig01_pchembl_dist.png", "caption": "캡션"},
        {"type": "table", "caption": "캡션",
         "header": ["항목", "값"], "rows": [["a", "b"]], "widths": [4.0, 6.0]}
      ]
    }
  ]
}

규칙 (전부 이 스크립트가 강제한다. JSON 에 적을 필요 없다)
  - 그림·표 번호는 문서에 나오는 순서로 자동 부여된다
  - 캡션은 항상 그림·표 아래, 9pt 회색 기울임, 가운데 정렬
  - 그림 바로 앞 문단과 그림은 같은 쪽에 유지된다
  - 표는 쪽을 넘어 쪼개지지 않는다
  - 절 제목은 혼자 앞 쪽에 남지 않는다
  - 본문 11pt 고정 (과제 조건). 여백 1.8cm. 그림 폭 16.5cm
  - 본문 글자 수는 "p" 블록만 센다. 표·캡션·제목·목차는 제외
"""

import json
import io
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

# ───────────────────────────── 고정 설정 ─────────────────────────────

BODY_PT = 11.0          # 과제 조건. 절대 바꾸지 않는다
CAPTION_PT = 9.0
TABLE_PT = 9.0
TITLE_PT = 20.0
HEADING_PT = 14.0

MARGIN_CM = 1.8
FIGURE_CM = 16.5
# 본문 합계 상한. SKILL.md 4절의 절별 상한을 모두 더한 값과 같아야 한다
# (500+700+600+500+500+500+700+400+200 = 4,600). 과제 기준은 "4,500자 내외".
TOTAL_LIMIT = 4600
REQUIRED_FIGS = 11       # 04_figures.md 기준. 늘리지 않는다
REQUIRED_TABLES = 5      # 04_figures.md 기준. 늘리지 않는다
MAX_FIG_PER_PAGE = 3    # 참고용 (강제하지 않음)

KFONT = "맑은 고딕"
CAPTION_COLOR = RGBColor(0x59, 0x59, 0x59)
HEADER_FILL = "D9E2F3"

FIG_DIR = os.path.join("experiment", "figures")
OUT_PATH = os.path.join("report", "FLT3_virtual_screening_report.docx")


# ───────────────────────────── 저수준 도우미 ─────────────────────────────

def _set_font(run, size_pt, bold=False, italic=False, color=None):
    run.font.size = Pt(size_pt)
    run.font.bold = bold
    run.font.italic = italic
    run.font.name = KFONT
    if color is not None:
        run.font.color.rgb = color
    rpr = run._element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    rfonts.set(qn("w:eastAsia"), KFONT)
    rfonts.set(qn("w:ascii"), KFONT)
    rfonts.set(qn("w:hAnsi"), KFONT)


def _field(paragraph, instruction, placeholder=""):
    """워드 필드(PAGE, TOC 등)를 문단에 삽입한다."""
    run = paragraph.add_run()
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = instruction
    sep = OxmlElement("w:fldChar")
    sep.set(qn("w:fldCharType"), "separate")
    text = OxmlElement("w:t")
    text.text = placeholder
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    for el in (begin, instr, sep, text, end):
        run._r.append(el)
    return run


def _cant_split(row):
    trpr = row._tr.get_or_add_trPr()
    el = OxmlElement("w:cantSplit")
    trpr.append(el)


def _shade(cell, fill):
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill)
    cell._tc.get_or_add_tcPr().append(shd)


def _repeat_header(row):
    trpr = row._tr.get_or_add_trPr()
    el = OxmlElement("w:tblHeader")
    trpr.append(el)


# ───────────────────────────── 문서 뼈대 ─────────────────────────────

def _setup_document():
    doc = Document()

    section = doc.sections[0]
    section.top_margin = Cm(MARGIN_CM)
    section.bottom_margin = Cm(MARGIN_CM)
    section.left_margin = Cm(MARGIN_CM)
    section.right_margin = Cm(MARGIN_CM)

    normal = doc.styles["Normal"]
    normal.font.name = KFONT
    normal.font.size = Pt(BODY_PT)
    rpr = normal.element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    rfonts.set(qn("w:eastAsia"), KFONT)
    normal.paragraph_format.line_spacing = 1.3
    normal.paragraph_format.space_after = Pt(6)

    h1 = doc.styles["Heading 1"]
    h1.font.name = KFONT
    h1.font.size = Pt(HEADING_PT)
    h1.font.bold = True
    h1.font.color.rgb = RGBColor(0, 0, 0)
    h1.paragraph_format.keep_with_next = True   # 제목만 앞 쪽에 남지 않게
    h1.paragraph_format.space_before = Pt(14)
    h1.paragraph_format.space_after = Pt(6)

    # 바닥글 쪽 번호
    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
    _field(footer, "PAGE", "1")
    for run in footer.runs:
        _set_font(run, CAPTION_PT)

    # 파일을 열 때 목차 필드를 자동 갱신
    settings = doc.settings.element
    uf = OxmlElement("w:updateFields")
    uf.set(qn("w:val"), "true")
    settings.append(uf)

    return doc


def _add_title(doc, title, subtitle_lines):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(4)
    _set_font(p.add_run(title), TITLE_PT, bold=True)

    if isinstance(subtitle_lines, str):
        # 문자열 한 줄을 넘겨도 글자 단위로 쪼개지지 않게 한다.
        subtitle_lines = [subtitle_lines] if subtitle_lines.strip() else []
    for line in subtitle_lines or []:
        sp = doc.add_paragraph()
        sp.alignment = WD_ALIGN_PARAGRAPH.CENTER
        sp.paragraph_format.space_after = Pt(2)
        _set_font(sp.add_run(line), BODY_PT)


def _add_toc(doc):
    head = doc.add_paragraph()
    head.paragraph_format.space_before = Pt(14)
    head.paragraph_format.space_after = Pt(4)
    head.paragraph_format.keep_with_next = True
    _set_font(head.add_run("목차"), HEADING_PT, bold=True)

    body = doc.add_paragraph()
    _field(body, 'TOC \\o "1-1" \\h \\z \\u',
           "목차가 비어 보이면 이 자리를 클릭하고 F9를 누르세요.")
    for run in body.runs:
        _set_font(run, BODY_PT)


# ───────────────────────────── 블록 렌더링 ─────────────────────────────

def _add_body_paragraph(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.first_line_indent = Pt(BODY_PT)
    _set_font(p.add_run(text), BODY_PT)
    return p


def _add_caption(doc, text):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after = Pt(10)
    _set_font(p.add_run(text), CAPTION_PT, italic=True, color=CAPTION_COLOR)
    return p


def _add_figure(doc, filename, number, caption, problems):
    path = os.path.join(FIG_DIR, filename)
    if not os.path.exists(path):
        problems.append("그림 파일 없음: %s" % path)
        return
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(4)
    p.paragraph_format.space_after = Pt(0)
    p.paragraph_format.keep_with_next = True     # 캡션과 붙인다
    p.paragraph_format.keep_together = True
    p.add_run().add_picture(path, width=Cm(FIGURE_CM))
    _add_caption(doc, "그림 %d. %s" % (number, caption))


def _add_table(doc, number, header, rows, caption, widths, problems):
    if not header:
        problems.append("표 %d: header 가 비어 있음" % number)
        return
    ncol = len(header)
    table = doc.add_table(rows=1, cols=ncol)
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER

    hdr = table.rows[0]
    for i, label in enumerate(header):
        cell = hdr.cells[i]
        cell.text = ""
        para = cell.paragraphs[0]
        para.alignment = WD_ALIGN_PARAGRAPH.CENTER
        _set_font(para.add_run(str(label)), TABLE_PT, bold=True)
        _shade(cell, HEADER_FILL)
    _repeat_header(hdr)

    for row_data in rows:
        cells = table.add_row().cells
        for i in range(ncol):
            value = str(row_data[i]) if i < len(row_data) else ""
            cells[i].text = ""
            para = cells[i].paragraphs[0]
            if i > 0:
                para.alignment = WD_ALIGN_PARAGRAPH.CENTER
            _set_font(para.add_run(value), TABLE_PT)

    if widths and len(widths) == ncol:
        # 워드는 기본적으로 열 너비를 자동 재계산한다. 고정 배치로 바꿔야
        # 지정한 너비가 지켜진다.
        table.autofit = False
        tbl_pr = table._tbl.tblPr
        layout = OxmlElement("w:tblLayout")
        layout.set(qn("w:type"), "fixed")
        tbl_pr.append(layout)
        for i, w in enumerate(widths):
            table.columns[i].width = Cm(float(w))
        for row in table.rows:
            for i, w in enumerate(widths):
                row.cells[i].width = Cm(float(w))

    # 표 전체를 한 쪽에 유지: 마지막 행을 뺀 모든 행의 문단에 keep_with_next
    all_rows = table.rows
    for idx, row in enumerate(all_rows):
        _cant_split(row)
        if idx < len(all_rows) - 1:
            for cell in row.cells:
                for para in cell.paragraphs:
                    para.paragraph_format.keep_with_next = True

    _add_caption(doc, "표 %d. %s" % (number, caption))


# ───────────────────────────── 본체 ─────────────────────────────

def _load_content(content_path):
    """폴더면 sec*.md 를, 파일이면 JSON 을 읽는다."""
    if os.path.isdir(content_path):
        import content_io
        return content_io.load_dir(content_path)
    with open(content_path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def build(content_path, out_path=OUT_PATH):
    data = _load_content(content_path)

    problems = []
    doc = _setup_document()
    _add_title(doc, data.get("title", ""), data.get("subtitle"))
    _add_toc(doc)

    fig_no = 0
    tbl_no = 0
    counts = []

    for sec in data.get("sections", []):
        heading = doc.add_paragraph(style="Heading 1")
        # 스타일에만 걸면 렌더러에 따라 무시된다. 문단에 직접 건다.
        heading.paragraph_format.keep_with_next = True
        heading.paragraph_format.keep_together = True
        heading.paragraph_format.page_break_before = False
        _set_font(heading.add_run("%s. %s" % (sec.get("num", "?"), sec.get("title", ""))),
                  HEADING_PT, bold=True)

        body_chars = 0
        blocks = sec.get("blocks", [])
        rendered = []   # 직전 본문 문단을 붙잡아 두기 위한 목록

        for i, block in enumerate(blocks):
            btype = block.get("type")

            if btype == "p":
                text = block.get("text", "")
                body_chars += len(text)
                rendered.append(_add_body_paragraph(doc, text))

            elif btype == "figure":
                # 바로 앞 본문 문단을 그림과 같은 쪽에 묶는다
                if rendered:
                    rendered[-1].paragraph_format.keep_with_next = True
                fig_no += 1
                _add_figure(doc, block.get("file", ""), fig_no,
                            block.get("caption", ""), problems)
                rendered = []

            elif btype == "table":
                if rendered:
                    rendered[-1].paragraph_format.keep_with_next = True
                tbl_no += 1
                _add_table(doc, tbl_no, block.get("header"), block.get("rows", []),
                           block.get("caption", ""), block.get("widths"), problems)
                rendered = []

            else:
                problems.append("알 수 없는 블록 종류: %r (%s절)" % (btype, sec.get("num")))

        counts.append({
            "num": sec.get("num"),
            "title": sec.get("title", ""),
            "chars": body_chars,
            "limit": int(sec.get("limit", 0)),
        })

    parent = os.path.dirname(out_path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    doc.save(out_path)
    return counts, fig_no, tbl_no, problems


def report_selfcheck(counts, fig_no, tbl_no, problems, out_path=OUT_PATH):
    print("")
    print("=" * 64)
    print("저장 전 자가 점검")
    print("=" * 64)
    print("")
    print("아래 글자수는 본문 문단만 센 값이다.")
    print("표 내용, 그림·표 캡션, 절 제목, 목차는 이미 제외돼 있다.")
    print("직접 세지 말고 이 숫자만 믿는다.")
    print("")
    print("%-4s %-28s %8s %8s  %s" % ("절", "제목", "글자수", "상한", "판정"))
    print("-" * 64)

    total = 0
    over = []
    for c in counts:
        total += c["chars"]
        ok = c["chars"] <= c["limit"]
        if not ok:
            over.append(c)
        title = c["title"]
        if len(title) > 26:
            title = title[:25] + "…"
        verdict = "OK" if ok else "%d자 줄여야 함" % (c["chars"] - c["limit"])
        print("%-4s %-28s %8d %8d  %s"
              % (c["num"], title, c["chars"], c["limit"], verdict))

    print("-" * 64)
    total_ok = total <= TOTAL_LIMIT
    print("%-33s %8d %8d  %s"
          % ("합계 (본문 문단만)", total, TOTAL_LIMIT, "OK" if total_ok else "초과"))
    print("")
    fig_ok = fig_no == REQUIRED_FIGS
    tbl_ok = tbl_no == REQUIRED_TABLES
    print("그림 %d개 / %d개  %s     표 %d개 / %d개  %s"
          % (fig_no, REQUIRED_FIGS, "OK" if fig_ok else "불일치",
             tbl_no, REQUIRED_TABLES, "OK" if tbl_ok else "불일치"))
    print("본문 %.0fpt / 여백 %.1fcm / 캡션 %.0fpt 회색 기울임"
          % (BODY_PT, MARGIN_CM, CAPTION_PT))
    print("저장 위치: %s" % out_path)

    if problems:
        print("")
        print("문제:")
        for p in problems:
            print("  - %s" % p)

    failed = (bool(problems) or bool(over) or not total_ok
              or not fig_ok or not tbl_ok)
    if failed:
        print("")
        print("점검 실패.")
        if not tbl_ok:
            print("")
            print("표가 %d개다. 반드시 %d개여야 한다."
                  % (tbl_no, REQUIRED_TABLES))
            print("04_figures.md 목록에 없는 표는 전부 삭제한다.")
            print("표를 새로 만들지 않는다. 분량을 줄이려고 표를 추가하면 안 된다.")
        if not fig_ok:
            print("")
            print("그림이 %d개다. 반드시 %d개여야 한다."
                  % (fig_no, REQUIRED_FIGS))
            print("04_figures.md 목록과 정확히 일치시킨다.")
        if over:
            worst = max(over, key=lambda c: c["chars"] - c["limit"])
            print("")
            print("다음 한 가지만 한다:")
            print("  report/report_content.json 의 %s절 p 블록에서 %d자를 줄인다."
                  % (worst["num"], worst["chars"] - worst["limit"]))
            print("  다른 절은 건드리지 않는다. 고친 뒤 이 명령을 다시 실행한다.")
            print("")
            print("줄이는 방법: (a) 앞 절에서 이미 말한 내용이 담긴 문장을 통째로 삭제")
            print("             (b) 수치가 나열된 문장은 그 절에 이미 있는 표의")
            print("                 행으로 옮기고 본문에는 결론만 남긴다.")
            print("                 표를 새로 만들지 않는다. 표는 총 %d개로 고정이다."
                  % REQUIRED_TABLES)
            print("             (c) 수식어와 접속 표현 삭제")
            print("문장을 새로 쓰지 말고 있는 문장을 지운다. 새로 쓰면 더 길어진다.")
            print("단어를 다른 표기로 바꾸지 말 것. 숫자는 03_results.md 그대로.")
    else:
        print("")
        print("점검 통과. 보고서가 완성됐다.")
        print("")
        print("여기서 작업을 끝낸다. 본문을 더 다듬지 않는다.")
        print("분량이 상한에 가깝거나 문장이 아쉬워 보여도 수정하지 않는다.")
        print("JSON을 다시 열지 않는다. 이 스크립트를 다시 실행하지 않는다.")
        print("SKILL.md 0-4절 형식으로 결과를 보고하고 종료한다.")
    return 1 if failed else 0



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
    _install_tee(os.path.join("report", "_check_build.txt"))
    if len(sys.argv) < 2:
        print("사용법: python build_report.py <content.json>")
        return 2
    content_path = sys.argv[1]
    out_path = sys.argv[2] if len(sys.argv) > 2 else OUT_PATH
    if not os.path.exists(content_path):
        print("내용 파일을 찾을 수 없음: %s" % content_path)
        return 2
    try:
        counts, fig_no, tbl_no, problems = build(content_path, out_path)
    except Exception as exc:
        print("")
        print("내용 파일을 읽지 못했다:")
        print("  %s" % exc)
        print("")
        print("해당 파일만 고치면 된다. 다른 절 파일은 건드리지 않는다.")
        return 2
    return report_selfcheck(counts, fig_no, tbl_no, problems, out_path)


if __name__ == "__main__":
    sys.exit(main())
