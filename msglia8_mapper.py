# msglia8_mapper.py
# Run from: C:\Users\xrysa\msglia8
# Requires: pip install anthropic
# Generates: msglia8_map.json (repository index used by msglia8_agent.py)
#
# Usage: python msglia8_mapper.py

import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parent
OUT  = REPO / "msglia8_map.json"

# ── HOC parser ────────────────────────────────────────────────────────────────

def parse_hoc(path: Path) -> dict:
    try:
        text = path.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        text = ""
    procs = re.findall(r'\bproc\s+(\w+)', text)
    funcs = re.findall(r'\bfunc\s+(\w+)', text)
    templates = re.findall(r'\bbegintemplate\s+(\w+)', text)
    return {
        "file": str(path.relative_to(REPO)).replace("\\", "/"),
        "procs": procs[:20],
        "funcs": funcs[:20],
        "templates": templates[:10],
        "size": len(text),
    }

# ── MOD parser ────────────────────────────────────────────────────────────────

def parse_mod(path: Path) -> dict:
    try:
        text = path.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        text = ""
    title  = ""
    suffix = ""
    ions   = []
    pp     = ""

    m = re.search(r'TITLE\s+(.+)', text)
    if m:
        title = m.group(1).strip()
    m = re.search(r'SUFFIX\s+(\w+)', text)
    if m:
        suffix = m.group(1)
    ions = re.findall(r'USEION\s+(\w+)', text)
    m = re.search(r'POINT_PROCESS\s+(\w+)', text)
    if m:
        pp = m.group(1)

    return {
        "file": str(path.relative_to(REPO)).replace("\\", "/"),
        "title": title,
        "suffix": suffix,
        "ions": ions,
        "point_process": pp,
        "size": len(text),
    }

# ── Python parser ─────────────────────────────────────────────────────────────

def parse_py(path: Path) -> dict:
    try:
        text = path.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        text = ""
    funcs   = re.findall(r'^def\s+(\w+)', text, re.MULTILINE)
    classes = re.findall(r'^class\s+(\w+)', text, re.MULTILINE)
    return {
        "file": str(path.relative_to(REPO)).replace("\\", "/"),
        "functions": funcs[:20],
        "classes": classes[:10],
        "size": len(text),
    }

# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    print(f"Indexing repository: {REPO}")

    hoc_files = sorted(REPO.rglob("*.hoc"))
    mod_files = sorted(REPO.rglob("*.mod"))
    py_files  = sorted(REPO.rglob("*.py"))

    # Exclude self
    py_files = [p for p in py_files if p.name not in ("msglia8_mapper.py", "msglia8_agent.py")]

    print(f"  HOC files : {len(hoc_files)}")
    print(f"  MOD files : {len(mod_files)}")
    print(f"  PY  files : {len(py_files)}")

    repo_map = {
        "hoc": [parse_hoc(p) for p in hoc_files],
        "mod": [parse_mod(p) for p in mod_files],
        "py":  [parse_py(p)  for p in py_files],
    }

    OUT.write_text(json.dumps(repo_map, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nIndex saved to: {OUT}")
    print("Done. Run msglia8_agent.py to start the agent.")

if __name__ == "__main__":
    main()
