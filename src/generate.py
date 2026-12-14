#!/usr/bin/env python3
"""Generate submission/n5.slp (83 ops) and submission/n6.slp (2,150 ops) from scratch."""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

from build_n5 import build_n5
from build_n6 import build_n6


def main() -> None:
    sub_dir = os.path.join(ROOT, "submission")
    os.makedirs(sub_dir, exist_ok=True)

    code5, ops5, stages5 = build_n5()
    p5 = os.path.join(sub_dir, "n5.slp")
    with open(p5, "w", encoding="ascii") as f:
        f.write(code5)
    print(f"Wrote {p5}: {ops5} ops | {stages5}")

    code6, ops6, stages6 = build_n6()
    p6 = os.path.join(sub_dir, "n6.slp")
    with open(p6, "w", encoding="ascii") as f:
        f.write(code6)
    print(f"Wrote {p6}: {ops6} ops")
    for k, v in stages6.items():
        print(f"  {k:22s}: {v:5d} ops")


if __name__ == "__main__":
    main()
