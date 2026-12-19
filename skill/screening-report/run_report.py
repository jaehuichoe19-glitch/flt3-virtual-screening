# -*- coding: utf-8 -*-
"""Run the screening-report pipeline as one deterministic checkpoint.

The writing model edits report/report_content.json; this runner performs the
three mechanical steps in order and stores UTF-8 logs.  It intentionally does
not retry or rewrite content: a failed validation points to the exact stage
that needs a small content edit.
"""

from __future__ import annotations

import io
import os
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
REPORT_DIR = ROOT / "report"
SKILL_DIR = ROOT / "skill" / "screening-report"
CONTENT = ROOT / "report" / "report_content.json"
LOG = REPORT_DIR / "_check_pipeline.txt"


def _run(label: str, args: list[str], out: io.TextIOBase) -> int:
    out.write("\n=== %s ===\n" % label)
    out.flush()
    child_env = os.environ.copy()
    # 자식 Python도 콘솔 기본 코드페이지가 아니라 UTF-8로 출력하게 한다.
    child_env["PYTHONIOENCODING"] = "utf-8"
    child_env["PYTHONUTF8"] = "1"
    proc = subprocess.run(
        [sys.executable, *args],
        cwd=str(ROOT),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        env=child_env,
    )
    out.write(proc.stdout)
    out.flush()
    # PowerShell의 cp949 스트림이 UTF-8 한글을 거부해도 파이프라인은
    # 실패하지 않아야 한다. 원문은 항상 UTF-8 로그에 보존한다.
    try:
        sys.stdout.write(proc.stdout)
    except UnicodeEncodeError:
        encoded = proc.stdout.encode(
            getattr(sys.stdout, "encoding", None) or "utf-8", errors="replace"
        )
        sys.stdout.buffer.write(encoded)
        sys.stdout.flush()
    return proc.returncode



def _ensure_docx(out: io.TextIOBase) -> bool:
    """조판에 필요한 python-docx가 있는지 확인하고, 없을 때만 설치한다."""
    try:
        import docx  # noqa: F401
        msg = "python-docx 확인됨."
        out.write("\n=== 0/3 의존성 확인 ===\n" + msg + "\n")
        print(msg)
        return True
    except ImportError:
        pass

    msg = "python-docx가 없어 설치한다: %s -m pip install python-docx" % sys.executable
    out.write("\n=== 0/3 의존성 확인 ===\n" + msg + "\n")
    print(msg)
    proc = subprocess.run(
        [sys.executable, "-m", "pip", "install", "python-docx"],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, encoding="utf-8", errors="replace",
    )
    out.write(proc.stdout)
    try:
        import docx  # noqa: F401
    except ImportError:
        fail = ("python-docx를 설치하지 못했다. 아래를 직접 실행한 뒤 다시 시도한다.\n"
                "    %s -m pip install python-docx\n" % sys.executable)
        out.write(fail)
        print(fail)
        return False
    ok = "설치 완료."
    out.write(ok + "\n")
    print(ok)
    return True


def main() -> int:
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    with io.open(LOG, "w", encoding="utf-8", newline="\n") as out:
        if not _ensure_docx(out):
            return 3

        if not CONTENT.is_file():
            message = "내용 파일이 없음: %s" % CONTENT.relative_to(ROOT)
            print(message)
            out.write(message + "\n")
            return 2

        code = _run("1/3 검산", [str(SKILL_DIR / "verify.py")], out)
        if code:
            out.write("\n검산 실패: validate/build를 실행하지 않음.\n")
            return code

        code = _run(
            "2/3 JSON 검증",
            [str(SKILL_DIR / "validate_report.py"), str(CONTENT)],
            out,
        )
        if code:
            out.write("\nJSON 검증 실패: report_content.json의 지적된 블록만 수정.\n")
            return code

        code = _run(
            "3/3 조판",
            [str(SKILL_DIR / "build_report.py"), str(CONTENT)],
            out,
        )
        if code:
            out.write("\n조판 점검 실패: _check_build.txt의 지적만 수정.\n")
            return code

        out.write("\n파이프라인 통과. 추가 실행하지 않음.\n")
        print("파이프라인 통과. 추가 실행하지 않음.")
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
