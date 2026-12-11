#!/usr/bin/env python3
"""Catch CUDA device lambdas written directly in GoogleTest bodies, without compiling ERF.

This checks the source spelling, not macro expansions or general C++ access rules.
NVCC remains the authoritative check for device code.
"""

import argparse
import re
from pathlib import Path


# Keep only the tokens relevant to the check. Match digit separators before quotes.
COMMENTS_AND_LITERALS = re.compile(
    r'''//(?:\\\n|[^\n])* | /\*.*?\*/ | R"(?P<delim>[^\s()\\]{0,16})\(.*?\)(?P=delim)"'''
    r''' | \b[0-9][\w.]* (?:'[\w.]+)+ '''
    r''' | "(?:\\.|[^"\\\n])*" | '(?:\\.|[^'\\\n])*' ''',
    re.DOTALL | re.VERBOSE,
)
TOKENS = re.compile(
    r"(?P<test>\b(?:TEST(?:_F|_P)?|TYPED_TEST(?:_P)?)\s*\(\s*\w+\s*,\s*\w+\s*\)\s*\{)"
    r"|(?P<open>\{)|(?P<close>\})"
    r"|(?P<device>\]\s*(?:__host__\s+)?(?:AMREX_GPU_(?:HOST_)?DEVICE|__device__)\b)"
)
CPP_SUFFIXES = {".cpp", ".cc", ".cxx", ".cu", ".h", ".hh", ".hpp", ".hxx", ".cuh"}


def violation_lines(source: str) -> list[int]:
    """Return the line of each device annotation inside a TEST body."""
    code = COMMENTS_AND_LITERALS.sub(lambda m: " " + "\n" * m[0].count("\n"), source)
    lines = []
    depth = 0
    for token in TOKENS.finditer(code):
        if token.lastgroup == "test":
            depth = 1
        elif depth:
            if token.lastgroup == "open":
                depth += 1
            elif token.lastgroup == "close":
                depth -= 1
            else:
                lines.append(1 + code.count("\n", 0, token.end()))
    return lines


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=Path("Tests/Unit"))
    root = parser.parse_args().root
    files = sorted(p for p in root.rglob("*") if p.suffix.lower() in CPP_SUFFIXES and p.is_file())
    if not files:
        parser.error(f"no C++ test sources under {root}")
    failed = False
    for path in files:
        for line in violation_lines(path.read_text(encoding="utf-8")):
            print(f"{path}:{line}: NVCC cannot compile a device lambda in a GoogleTest body; "
                  "move it to a namespace-scope helper.")
            failed = True
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
