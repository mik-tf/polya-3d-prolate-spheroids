#!/usr/bin/env python3
"""Driver for the C99 interval certificate of the Abel total-variation integral.

For each rho strip [rl, rh] the C program polya_3d_prolate_tv_cert.c returns an
outward-rounded upper bound I_ub with

    sup_{rho in [rl, rh]}  rho * int_0^1 V_rho(t) dt  <=  I_ub,

where V_rho is the running-max majorant of the Abel TV density T(t) (blueprint
Sec. 4, item (5)).  The HF certifier then uses

    err_tv <= b R I_ub / (4 rl),   b = rho^(1/3),           (HF1, HF2)
    tv_sc  <= I_ub / (4 sqrt(x0))  on [0, 1/50]              (HF3).

This driver:
  1. compiles the C source at -O2 and -O0 with -frounding-math -fno-fast-math
     -ffp-contract=off and checks that the -O2 binary has zero FMA instructions;
  2. checks that the -O2 and -O0 selftest outputs are bit-identical;
  3. runs every HF strip (the top strip [99/100, 1] split into 4 sub-strips),
     plus the HF3 strip [0, 1/50], passing rl rounded down and rh rounded up
     to doubles, so each double strip contains the exact Fraction strip;
  4. writes results/polya_3d_prolate_tv_cert.json.

No sampling: every value is a rigorous interval bound over the whole strip.
"""
import json
import math
import os
import re
import subprocess
from fractions import Fraction
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent
ROOT_DIR = CODE_DIR.parent
RESULTS_DIR = ROOT_DIR / "results"
SRC = CODE_DIR / "polya_3d_prolate_tv_cert.c"
SCRATCH = Path(os.environ.get("TV_SCRATCH", str(ROOT_DIR / "build" / "tvc")))

HF_EDGES = [
    Fraction(1, 50), Fraction(1, 40), Fraction(3, 100), Fraction(1, 25),
    Fraction(1, 20), Fraction(3, 50), Fraction(2, 25), Fraction(1, 10),
    Fraction(3, 25), Fraction(3, 20), Fraction(1, 5), Fraction(1, 4),
    Fraction(3, 10), Fraction(7, 20), Fraction(2, 5), Fraction(9, 20),
    Fraction(1, 2), Fraction(11, 20), Fraction(3, 5), Fraction(13, 20),
    Fraction(7, 10), Fraction(3, 4), Fraction(4, 5), Fraction(17, 20),
    Fraction(9, 10), Fraction(47, 50), Fraction(24, 25), Fraction(49, 50),
    Fraction(197, 200), Fraction(99, 100), Fraction(1, 1),
]
TOP_SPLIT = [Fraction(99, 100), Fraction(199, 200), Fraction(999, 1000), Fraction(9999, 10000), Fraction(1, 1)]
HF3_STRIP = (Fraction(0), Fraction(1, 50))


def dbl_down(f: Fraction) -> float:
    x = float(f)
    while Fraction(x) > f:
        x = math.nextafter(x, -math.inf)
    return x


def dbl_up(f: Fraction) -> float:
    x = float(f)
    while Fraction(x) < f:
        x = math.nextafter(x, math.inf)
    return x


def build():
    SCRATCH.mkdir(parents=True, exist_ok=True)
    flags = ["-std=c99", "-Wall", "-fopenmp", "-frounding-math", "-fno-fast-math",
             "-ffp-contract=off", "-mno-fma", "-fno-builtin", f"-I{CODE_DIR}"]
    bins = {}
    for opt in ("-O2", "-O0"):
        out = SCRATCH / f"tv_cert{opt.replace('-', '_')}"
        r = subprocess.run(["gcc", opt, *flags, str(SRC), "-o", str(out)], capture_output=True, text=True)
        if r.returncode != 0:
            raise SystemExit(f"gcc {opt} failed:\n{r.stderr}")
        dyn = subprocess.check_output(["readelf", "-d", str(out)], text=True)
        if "libm.so" in dyn:
            raise SystemExit(f"libm.so linked in {out}")
        bins[opt] = out
    dis = subprocess.check_output(["objdump", "-d", str(bins["-O2"])], text=True)
    fma = [ln for ln in dis.splitlines() if re.search(r"\bv?f(n)?m(add|sub)", ln)]
    if fma:
        raise SystemExit(f"FMA instructions found in -O2 binary: {len(fma)}")
    s2 = subprocess.check_output([str(bins["-O2"]), "--selftest"], text=True)
    s0 = subprocess.check_output([str(bins["-O0"]), "--selftest"], text=True)
    if s2 != s0 or not s2.strip():
        raise SystemExit("selftest -O2 and -O0 outputs differ (or are empty)")
    return bins["-O2"], s2


def run_strip(binary: Path, lo: Fraction, hi: Fraction):
    rl, rh = dbl_down(lo), dbl_up(hi)
    out = subprocess.check_output([str(binary), rl.hex(), rh.hex()], text=True).split()
    I_ub, V0 = float.fromhex(out[0]), float.fromhex(out[1])
    if not (math.isfinite(I_ub) and I_ub > 0):
        raise SystemExit(f"bad I_ub on [{lo}, {hi}]: {out}")
    return {
        "rho_lo": str(lo), "rho_hi": str(hi),
        "rl_double_hex": rl.hex(), "rh_double_hex": rh.hex(),
        "I_ub_hex": out[0], "I_ub": I_ub, "V0_hex": out[1], "V0": V0,
        "boxes": int(out[2]),
    }


def main():
    binary, selftest = build()
    print("  PASS: polya_3d_prolate_tv_cert.c compiled (-O2 & -O0), FMA=0, selftest bit-identical")
    hf3 = run_strip(binary, *HF3_STRIP)
    print(f"  HF3 [0, 1/50]: I_ub = {hf3['I_ub']:.6f} ({hf3['boxes']} boxes)")
    strips = []
    total_boxes = hf3["boxes"]
    for lo, hi in zip(HF_EDGES[:-1], HF_EDGES[1:]):
        if lo == Fraction(99, 100):
            subs = [run_strip(binary, a, b) for a, b in zip(TOP_SPLIT[:-1], TOP_SPLIT[1:])]
        else:
            subs = [run_strip(binary, lo, hi)]
        I_ub = max(s["I_ub"] for s in subs)
        I_hex = max(subs, key=lambda s: s["I_ub"])["I_ub_hex"]
        total_boxes += sum(s["boxes"] for s in subs)
        strips.append({"rho_lo": str(lo), "rho_hi": str(hi), "I_ub": I_ub, "I_ub_hex": I_hex, "subs": subs})
        print(f"  strip [{lo}, {hi}]: I_ub = {I_ub:.6f}")
    res = {
        "description": "Upper bounds I_ub >= sup_rho rho * int_0^1 V_rho(t) dt for the Abel TV majorant (blueprint Sec. 4 (5)); "
                       "err_tv <= b R I_ub/(4 rho_lo), tv_sc <= I_ub/(4 sqrt(x0)).",
        "source": SRC.name,
        "selftest": selftest,
        "fma_instructions": 0,
        "o2_equals_o0": True,
        "hf3_strip": hf3,
        "hf_strips": strips,
        "total_boxes": total_boxes,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = RESULTS_DIR / "polya_3d_prolate_tv_cert.json"
    out.write_text(json.dumps(res, indent=2) + "\n")
    print(f"  wrote {out} (total boxes {total_boxes})")


if __name__ == "__main__":
    main()
