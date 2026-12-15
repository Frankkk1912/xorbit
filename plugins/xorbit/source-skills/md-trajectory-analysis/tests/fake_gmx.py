#!/usr/bin/env python3
"""A stand-in for `gmx` in tests: records each call and writes plausible outputs.

It knows nothing about molecular dynamics. It exists so the tests can check
what the analysis asks GROMACS to do, and what it records afterwards, on a
machine that has no GROMACS.
"""

import json
import os
import re
import sys
from pathlib import Path

OUTPUT_FLAGS = ("-o", "-on", "-od", "-num", "-ox", "-v", "-av", "-l", "-2d")


def series(unit: str) -> str:
    rows = "\n".join(f"{index * (0.01 if unit == 'ns' else 10):g} {0.1 + index * 0.01:.3f}" for index in range(6))
    return f'@    xaxis  label "Time ({unit})"\n@    yaxis  label "Value"\n{rows}\n'


def main() -> int:
    argv = sys.argv[1:]
    quiet = not argv or argv[0] in ("--version", "dump", "check")
    stdin = "" if quiet or sys.stdin.isatty() else sys.stdin.read()
    log = os.environ.get("FAKE_GMX_LOG")
    if log:
        with open(log, "a", encoding="utf-8") as handle:
            handle.write(json.dumps({"argv": argv, "stdin": stdin.split()}) + "\n")
    if not argv or argv[0] == "--version":
        print("GROMACS version:    2023.4-fake")
        return 0
    command = argv[0]
    if command == os.environ.get("FAKE_GMX_FAIL"):
        print("Fatal error: asked to fail", file=sys.stderr)
        return 1
    if command == "dump":
        print("   ref-t:         310")
        return 0
    if command == "check":
        print("Time            6     10.000", file=sys.stderr)
        return 0
    if command == "select":
        names = re.findall(r'(?:^|;\s*)"([^"]+)"', argv[argv.index("-select") + 1])
        empty = os.environ.get("FAKE_GMX_EMPTY_GROUP", "")
        text = "".join(f"[ {name} ]\n{'' if name == empty else '1 2 3'}\n" for name in names)
        Path(argv[argv.index("-on") + 1]).write_text(text, encoding="utf-8")
        return 0
    unit = "ns" if "-tu" in argv and argv[argv.index("-tu") + 1] == "ns" else "ps"
    for flag in OUTPUT_FLAGS:
        if flag not in argv:
            continue
        target = Path(argv[argv.index(flag) + 1])
        if target.suffix == ".xvg":
            target.write_text(series(unit), encoding="utf-8")
        elif target.suffix == ".dat":
            target.write_text("~HHH~\n" * 6, encoding="utf-8")
        else:
            target.write_text(f"{command} {flag} {os.environ.get('FAKE_GMX_SALT', '')}\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
