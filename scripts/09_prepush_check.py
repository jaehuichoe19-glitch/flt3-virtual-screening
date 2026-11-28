import subprocess, re
from pathlib import Path

def git(*a):
    return subprocess.run(["git", *a], capture_output=True, text=True,
                          encoding="utf-8").stdout

files = [f for f in git("ls-files").splitlines() if f]
print("추적 중인 파일:", len(files))

big, total = [], 0
for f in files:
    p = Path(f)
    if p.exists():
        n = p.stat().st_size
        total += n
        big.append((n, f))
big.sort(reverse=True)
print("합계 %.1f MB" % (total / 1e6))
print()
print("큰 파일 상위 10:")
for n, f in big[:10]:
    flag = "   <<< 100MB 초과! 제외 필요" if n > 100e6 else ""
    print("  %8.2f MB  %s%s" % (n / 1e6, f, flag))

PAT = re.compile(r"(api[_-]?key|secret|token|bearer|UPSTAGE|OPENAI|ANTHROPIC"
                 r"|sk-[A-Za-z0-9]{10}|ghp_)", re.I)
TEXT = {".py", ".json", ".toml", ".md", ".txt", ".yaml", ".yml", ".ps1", ".cfg", ".ini"}
hits = []
for f in files:
    p = Path(f)
    if p.suffix.lower() not in TEXT or not p.exists() or p.stat().st_size > 2e6:
        continue
    for i, line in enumerate(
            p.read_text(encoding="utf-8", errors="ignore").splitlines(), 1):
        if PAT.search(line):
            hits.append((f, i, line.strip()[:110]))
print()
print("비밀정보 의심 줄: %d" % len(hits))
for f, i, line in hits[:30]:
    print("  %s:%d  %s" % (f, i, line))

print()
for d in ("experiment", "skill", "report"):
    print("%s/ 추적 파일 %d개" % (d, len([x for x in files if x.startswith(d + "/")])))
