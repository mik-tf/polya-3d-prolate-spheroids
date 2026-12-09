#!/usr/bin/env python3
"""Combine per-strip C99 delta-band certificates into one results file.

The archived C99 compact grid (results/polya_3d_prolate_compact_grid_cert.json) certifies each of
the 27 middle strips on lam in [9.86, lam_max]. When the high-frequency certificate needs a strip
to start higher than that lam_max, the same C99 source is run in delta mode,

    polya_3d_prolate_certify --delta <strip> <lam_floor> <lam_top> <out_json>

with lam_floor equal to the archived lam_max, so the box descent certifies only the new band
[lam_floor, lam_top]. The full grid is never re-run.

Usage: polya_3d_prolate_compact_grid_delta_combine.py <dir with bands.txt and strip<i>.json>

bands.txt lists one band per line: "<strip> <lam_floor> <lam_top>". The script checks that every
listed band has a CERTIFIED json with matching strip, lam_lo, lam_hi and that lam_floor equals the
archived lam_max of that strip, then writes results/polya_3d_prolate_compact_grid_delta.json.
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    src = Path(sys.argv[1])
    grid = json.loads((RESULTS / "polya_3d_prolate_compact_grid_cert.json").read_text())
    strips = grid["strips"]
    bands = []
    failures = 0
    for line in (src / "bands.txt").read_text().split("\n"):
        if not line.strip():
            continue
        i, lo, hi = line.split()
        i = int(i)
        f = src / f"strip{i}.json"
        if not f.exists():
            print(f"FAIL: missing {f.name}")
            failures += 1
            continue
        d = json.loads(f.read_text())
        ok = (
            d["status"] == "CERTIFIED"
            and d["strip"] == i
            and Fraction(d["lam_lo"]) == Fraction(lo)
            and Fraction(d["lam_hi"]) == Fraction(hi)
            and Fraction(d["lam_lo"]) == Fraction(strips[i]["lam_max"])
            and d["rho_lo_frac"] == strips[i]["rho_lo_frac"]
            and d["rho_hi_frac"] == strips[i]["rho_hi_frac"]
        )
        print(f"  strip {i:2d} [{d['rho_lo_frac']}, {d['rho_hi_frac']}] lam in [{d['lam_lo']}, {d['lam_hi']}] "
              f"boxes={d['boxes']} {'PASS' if ok else 'FAIL'}")
        if not ok:
            failures += 1
        bands.append(d)
    out = {
        "certificate": "polya_3d_prolate_compact_grid_delta",
        "status": "CERTIFIED" if failures == 0 else "FAILED",
        "failures": failures,
        "base_certificate": "polya_3d_prolate_compact_grid_cert.json",
        "rule": "band lam_lo equals the archived lam_max of its strip; coverage becomes [9.86, lam_hi]",
        "total_sub_strips": sum(d["sub_strips"] for d in bands),
        "total_boxes": sum(d["boxes"] for d in bands),
        "bands": sorted(bands, key=lambda d: d["strip"]),
    }
    (RESULTS / "polya_3d_prolate_compact_grid_delta.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"STATUS: {out['status']} bands={len(bands)} failures={failures} boxes={out['total_boxes']}")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
