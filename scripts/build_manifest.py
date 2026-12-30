#!/usr/bin/env python3
"""Build or verify deterministic SHA-256 manifest.json of all repo files."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

from guard import enforce_unoptimized

enforce_unoptimized()

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "manifest.json"
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json"}


def collect_hashes() -> dict[str, str]:
    entries: dict[str, str] = {}
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(ROOT)
        if any(part in EXCLUDE_DIRS for part in rel.parts):
            continue
        if rel.name in EXCLUDE_FILES or rel.suffix in {".pyc", ".pyo"}:
            continue
        if rel.as_posix() == "cpp/crosscheck":
            # compiled binary is regenerated during verify.sh, not tracked in git
            continue
        h = hashlib.sha256(path.read_bytes()).hexdigest()
        entries[rel.as_posix()] = h
    return entries


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "--verify"
    current = collect_hashes()
    if mode == "--write":
        payload = {"algorithm": "sha256", "file_count": len(current), "files": current}
        MANIFEST.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"Wrote manifest.json ({len(current)} files)")
        return
    if mode == "--verify":
        if not MANIFEST.is_file():
            sys.stderr.write("ERROR: manifest.json missing\n")
            raise SystemExit(1)
        stored = json.loads(MANIFEST.read_text(encoding="utf-8"))
        if stored.get("files") != current:
            s_files = stored.get("files", {})
            for k in sorted(set(s_files) | set(current)):
                if s_files.get(k) != current.get(k):
                    sys.stderr.write(f"MANIFEST MISMATCH: {k}\n")
            raise SystemExit(1)
        print(f"manifest.json verified: {len(current)} files")
        return
    sys.stderr.write(f"Unknown mode: {mode}\n")
    raise SystemExit(2)


if __name__ == "__main__":
    main()
