#!/usr/bin/env python3
"""Verify arithmetic sums and competition rankings in a Mock Grader markdown scorecard."""

from __future__ import annotations

import pathlib
import re
import sys


def competition_ranks(values: list[int]) -> list[int]:
    sorted_desc = sorted(values, reverse=True)
    return [sorted_desc.index(v) + 1 for v in values]


def parse_int(cell: str) -> int:
    m = re.search(r"-?\d+", cell.replace("**", "").strip())
    if not m:
        raise ValueError(f"Cannot parse integer from cell: {cell!r}")
    return int(m.group(0))


def verify_markdown(path: pathlib.Path) -> int:
    lines = path.read_text(encoding="utf-8").splitlines()
    rows = []
    for line in lines:
        if not line.strip().startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 13:
            continue
        if not re.search(r"#\d+", cells[3]):
            continue
        try:
            ov_rk = parse_int(cells[0])
            sv_rk = parse_int(cells[1])
            fe_rk = parse_int(cells[2])
            cid = cells[3].replace("**", "").strip()
            a1 = parse_int(cells[6])
            a2 = parse_int(cells[7])
            a3 = parse_int(cells[8])
            a4 = parse_int(cells[9])
            scival = parse_int(cells[10])
            a5 = parse_int(cells[11])
            total = parse_int(cells[12])
        except ValueError:
            continue
        rows.append(
            {
                "cid": cid,
                "ov_rk": ov_rk,
                "sv_rk": sv_rk,
                "fe_rk": fe_rk,
                "a1": a1,
                "a2": a2,
                "a3": a3,
                "a4": a4,
                "scival": scival,
                "a5": a5,
                "total": total,
            }
        )

    if not rows:
        print(f"ERROR: No scorecard rows parsed from {path}")
        return 1

    errors: list[str] = []
    for r in rows:
        if r["a1"] + r["a2"] + r["a3"] + r["a4"] != r["scival"]:
            errors.append(f"{r['cid']}: A1..A4 sum != Sci-Val ({r['scival']})")
        if r["scival"] + r["a5"] != r["total"]:
            errors.append(f"{r['cid']}: Sci-Val + A5 != Total ({r['total']})")

    exp_ov = competition_ranks([r["total"] for r in rows])
    exp_sv = competition_ranks([r["scival"] for r in rows])
    exp_fe = competition_ranks([r["a5"] for r in rows])

    for i, r in enumerate(rows):
        if r["ov_rk"] != exp_ov[i]:
            errors.append(f"{r['cid']}: Ov. Rk {r['ov_rk']} != expected {exp_ov[i]}")
        if r["sv_rk"] != exp_sv[i]:
            errors.append(f"{r['cid']}: Sci-Val Rk {r['sv_rk']} != expected {exp_sv[i]}")
        if r["fe_rk"] != exp_fe[i]:
            errors.append(f"{r['cid']}: Feas. Rk {r['fe_rk']} != expected {exp_fe[i]}")

    if errors:
        print(f"FAILED ({len(errors)} errors across {len(rows)} rows):")
        for e in errors:
            print(f"  - {e}")
        return 1

    print(f"PASSED: {len(rows)} scorecard rows verified (sums + all 3 competition ranks exact).")
    return 0


def main() -> int:
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <scorecard.md>")
        return 2
    return verify_markdown(pathlib.Path(sys.argv[1]))


if __name__ == "__main__":
    raise SystemExit(main())
