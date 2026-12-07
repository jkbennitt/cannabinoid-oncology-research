#!/usr/bin/env python3
from __future__ import annotations

import io
import re
import sys
import tokenize
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VENDOR_ROOT = ROOT / "kernels" / "vendor"
RUST_ALLOW_RE = re.compile(r"#!?\s*\[\s*allow\s*\(")


def is_vendored_third_party(path: Path) -> bool:
    try:
        path.resolve().relative_to(VENDOR_ROOT.resolve())
    except ValueError:
        return False
    return True


def iter_first_party_python_files() -> list[Path]:
    files: list[Path] = []
    for py_dir_name in ("kernels", "scripts"):
        py_dir = ROOT / py_dir_name
        if not py_dir.exists():
            continue
        for py_file in sorted(py_dir.rglob("*.py")):
            if py_dir_name == "kernels" and is_vendored_third_party(py_file):
                continue
            files.append(py_file)
    return files


def scan_rust_file(path: Path) -> list[str]:
    violations: list[str] = []
    text = path.read_text(encoding="utf-8")
    n = len(text)
    i = 0
    line = 1
    in_string = False
    in_char = False
    raw_hashes: int | None = None

    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""

        if ch == "\n":
            line += 1
            i += 1
            continue

        if raw_hashes is not None:
            if ch == '"' and text[i + 1 : i + 1 + raw_hashes] == "#" * raw_hashes:
                i += 1 + raw_hashes
                raw_hashes = None
            else:
                i += 1
            continue

        if in_string:
            if ch == "\\":
                i += 2
                continue
            if ch == '"':
                in_string = False
            i += 1
            continue

        if in_char:
            if ch == "\\":
                i += 2
                continue
            if ch == "'":
                in_char = False
            i += 1
            continue

        if ch == "r" and nxt in ('"', "#"):
            j = i + 1
            while j < n and text[j] == "#":
                j += 1
            if j < n and text[j] == '"':
                raw_hashes = j - (i + 1)
                i = j + 1
                continue

        if ch == '"':
            in_string = True
            i += 1
            continue

        if ch == "'" and i + 2 < n and (text[i + 2] == "'" or (text[i + 1] == "\\" and i + 3 < n)):
            in_char = True
            i += 1
            continue

        if ch == "/" and nxt == "/":
            violations.append(f"{path.relative_to(ROOT)}:{line}: inline Rust comment prohibited")
            while i < n and text[i] != "\n":
                i += 1
            continue

        if ch == "/" and nxt == "*":
            violations.append(f"{path.relative_to(ROOT)}:{line}: block Rust comment prohibited")
            i += 2
            while i + 1 < n and not (text[i] == "*" and text[i + 1] == "/"):
                if text[i] == "\n":
                    line += 1
                i += 1
            i += 2
            continue

        i += 1

    for idx, raw_line in enumerate(text.splitlines(), start=1):
        if RUST_ALLOW_RE.search(raw_line):
            violations.append(f"{path.relative_to(ROOT)}:{idx}: #[allow(...)] suppression prohibited")

    return violations


def scan_python_file(path: Path) -> list[str]:
    violations: list[str] = []
    text = path.read_text(encoding="utf-8")
    in_pep723_block = False

    for tok in tokenize.generate_tokens(io.StringIO(text).readline):
        if tok.type != tokenize.COMMENT:
            continue
        lineno = tok.start[0]
        content = tok.string.strip()
        if lineno == 1 and content.startswith("#!"):
            continue
        if content == "# /// script":
            in_pep723_block = True
            continue
        if in_pep723_block:
            if content == "# ///":
                in_pep723_block = False
            continue
        violations.append(f"{path.relative_to(ROOT)}:{lineno}: Python comment prohibited ({content})")

    return violations


def main() -> int:
    violations: list[str] = []

    crates_dir = ROOT / "crates"
    if crates_dir.exists():
        for rs_file in sorted(crates_dir.rglob("*.rs")):
            violations.extend(scan_rust_file(rs_file))

    for py_file in iter_first_party_python_files():
        violations.extend(scan_python_file(py_file))

    if violations:
        print("NO-COMMENTS AUDIT FAILED:")
        for v in violations:
            print(f"  - {v}")
        return 1

    print(
        "NO-COMMENTS AUDIT PASSED: 0 comments and 0 lint suppressions in first-party source; "
        "kernels/vendor is excluded."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
