#!/usr/bin/env python3
"""Hygiene, leak, bytecode, and Markdown math/heading validator."""

from __future__ import annotations

import re
import sys
from pathlib import Path

from guard import enforce_unoptimized

enforce_unoptimized()

ROOT = Path(__file__).resolve().parent.parent

LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"answer_keys/",
    r"physics-commons/repairs",
    r"ghp_[A-Za-z0-9]{20,}",
    r"github_pat_[A-Za-z0-9_]{20,}",
    r"sk-[A-Za-z0-9]{20,}",
    r"xhuang6@nersc",
    r"xhuang6@lbl",
]


def check_markdown_math(md_path: Path) -> list[str]:
    errs: list[str] = []
    text = md_path.read_text(encoding="utf-8")
    lines = text.splitlines()

    # Check zero fenced > ```math blocks and zero nested headings / ####
    in_fence = False
    for idx, ln in enumerate(lines, 1):
        if re.match(r"^\s*>\s*```math", ln):
            errs.append(f"{md_path.name}:{idx}: forbidden '> ```math' block")
        if re.match(r"^\s*```", ln):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        if re.match(r"^[ \t]+### ", ln):
            errs.append(f"{md_path.name}:{idx}: nested indented '### ' heading")
        if re.match(r"^#### ", ln):
            errs.append(f"{md_path.name}:{idx}: forbidden '#### ' heading")

    # Strip fenced code blocks and inline code spans before counting $ / $$
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped = re.sub(r"`[^`\n]*`", "", stripped)
    # Remove escaped \$
    stripped = stripped.replace(r"\$", "")
    dd_count = stripped.count("$$")
    if dd_count % 2 != 0:
        errs.append(f"{md_path.name}: unbalanced $$ ({dd_count})")
    single_stripped = stripped.replace("$$", "")
    d_count = single_stripped.count("$")
    if d_count % 2 != 0:
        errs.append(f"{md_path.name}: unbalanced $ ({d_count})")
    return errs


def main() -> None:
    pyc_files = [
        p for p in ROOT.rglob("*")
        if ".git" not in p.parts and (p.suffix in {".pyc", ".pyo"} or p.name == "__pycache__")
    ]
    pyc_count = len(pyc_files)

    pdf_tex_files = [
        p for p in ROOT.rglob("*")
        if ".git" not in p.parts and p.is_file() and p.suffix.lower() in {".pdf", ".tex"}
    ]

    leak_hits = 0
    leak_details: list[str] = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file() or ".git" in p.parts or p.suffix in {".png", ".jpg"}:
            continue
        if p.name == "crosscheck":
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for pat in LEAK_PATTERNS:
            if re.search(pat, txt):
                # Allow validate_docs.py itself to list the regex patterns
                if p.name == "validate_docs.py":
                    continue
                leak_hits += 1
                leak_details.append(f"{p.relative_to(ROOT)} matched {pat}")

    md_errs: list[str] = []
    for md in sorted(ROOT.glob("*.md")):
        md_errs.extend(check_markdown_math(md))

    print(f"PYC_COUNT={pyc_count}")
    print(f"PDF_TEX_COUNT={len(pdf_tex_files)}")
    print(f"LEAK_HITS={leak_hits}")
    print(f"MD_ERRORS={len(md_errs)}")
    for d in leak_details:
        print(f"  LEAK: {d}")
    for e in md_errs:
        print(f"  MD_ERR: {e}")

    if pyc_count != 0 or len(pdf_tex_files) != 0 or leak_hits != 0 or len(md_errs) != 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
