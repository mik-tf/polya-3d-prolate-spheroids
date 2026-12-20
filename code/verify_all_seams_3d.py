#!/usr/bin/env python3
"""
Pillar 5: Fail-Closed End-to-End Seam Auditor & SHA-256 Certificate Verifier
for Polya's Dirichlet Conjecture on ALL 3D Prolate Spheroids E_e (e in [0, 1)).

Run strictly under `python3 -O code/verify_all_seams_3d.py` (never relies on `assert`!).
Verifies:
  1. Zero-Mathlib Lean 4 (v4.36.0) fresh build, zero sorry/native_decide/custom axioms,
     and all 15 exported theorem axioms in {propext, Classical.choice, Quot.sound}.
  2. Both C99 certifiers (compact grid and oscillation constants) fresh compile (-O2 and -O0 with
     -frounding-math -fno-fast-math -ffp-contract=off), FMA == 0 via objdump, and -O2 == -O0
     bit-identical selftest.
  3. Exact Fraction union-coverage and zero-gap seam checks across ALL 7 regimes covering
     every (rho, lam) in (0, 1] x [0, +inf).
  4. Under --strict: every pinned standalone proof script re-run with `python3 -O`, exit 0 required.
  5. SHA-256 manifest written to results/polya_3d_prolate_seam_audit.json.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CODE_DIR = ROOT / "code"
RESULTS_DIR = ROOT / "results"
LEAN_DIR = ROOT / "lean" if (ROOT / "lean").is_dir() else ROOT / "polya-3d-prolate-lean"
SCRATCH_DIR = Path(os.environ.get("POLYA3D_BUILD_DIR", str(ROOT / "build")))

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}

EXPECTED_LEAN_THEOREMS = [
    "Polya3D.radial_schwarzian_sos_neg",
    "Polya3D.radial_turning_point_q1_lb",
    "Polya3D.radial_turning_point_ge_nu2",
    "Polya3D.radial_turning_point_q1_from_eq",
    "Polya3D.radial_forbidden_factor_ge",
    "Polya3D.angular_schwarzian_sos_pos",
    "Polya3D.angular_u2_ge_u",
    "Polya3D.abel_summation_discrete_bound",
    "Polya3D.abel_summation_hf3_tail_bound",
    "Polya3D.top_row_k0_allowance",
    "Polya3D.all_k_row_sum_overhead",
    "Polya3D.prolate_3d_box_monotonicity",
    "Polya3D.prolate_3d_ball_transfer",
    "Polya3D.polya_3d_prolate_master_assembly",
    "Polya3D.concrete_rat_consistency_witness",
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        print(f"AUDIT FAILURE: {msg}", file=sys.stderr)
        sys.exit(1)


def num(d, key):
    """Exact rational value of d[key]: prefer the decimal string d[key + '_str'] (written by the
    certifiers, exact in Fraction); else the JSON number (a binary double, converted exactly)."""
    sk = key + "_str"
    if sk in d:
        return Fraction(d[sk])
    return Fraction(d[key])


def fq(x):
    """Exact rational value of a JSON number (binary double, via its shortest repr, which is the
    decimal the producers fed to iv.mpf(str(edge)))."""
    if isinstance(x, bool):
        raise TypeError("bool is not a number")
    if isinstance(x, int):
        return Fraction(x)
    return Fraction(repr(float(x)))


# SHA-256 pins of the certified artifacts, keyed by path relative to ROOT. Refresh with --pin after
# any intended change to a pinned file, then paste the printed lines here.
# Empty value: reported UNPINNED (fails only under --strict). Non-empty mismatch: always fails.
PINNED_SHA256 = {
    "code/iv_zerolibm.h": "d00d90d461abb155ba832d019bb0d0ceeb83ad86447acd7618b07714be2d4840",
    "code/c99_zerolibm_cert.json": "d45ab9458a2a81220f389fde360f1582ded8450585b16af09d50baf3dbd93c57",
    "code/polya_3d_prolate_lemmas12_cert.py": "fd9796099c4d739181d69bea28f0b654c1fcf443992d5e7860cc5969d1401dd3",
    "code/polya_3d_prolate_endpoints_cert.py": "7edafbdb12da7d37289838358d50ceebc796e231574c7a715a2c122f05513ded",
    "code/polya_3d_prolate_hf_iv_cert.py": "1bab21c353c865c77658a7b8c0601c768f39d08d2e8faa54ab95a8a4ae60b04a",
    "code/polya_3d_prolate_certify.c": "9b7fb6e217baeccec31de895038ea4e6afc625e930e381b47f7ea7edc1287a97",
    "code/polya_3d_prolate_c99_crosscheck_iv.py": "3b839d726ef2a65abf3511d5f3a6071550f66a96da313e078b4f2ec3990e7b6b",
    "code/polya_3d_prolate_osc_cert.c": "95666ef16bc07992f790c8957a7b891baa158492f65cf3c42271bb4297d8e4cb",
    "code/polya_3d_prolate_osc_crosscheck_iv.py": "3aa478707e6294f403eb2b0ba089037c27e74ce253ff25f4589092494747ea68",
    "code/polya_3d_prolate_compact_grid_delta_combine.py": "259625aa6e39c9bda879fdc8e2d1894235fa895043dd5cc461ea9f1a7ec686c8",
    "code/verify_near_zero_identity.py": "d6d937a14dae57356963426ecb6d08067d00d4bcdfe3af77345c5a2e15f70086",
    "code/polya_3d_prolate_angular_window_proof.py": "c4e66e5821a30b6da7bc73381326f9d3fa13c6e1706ed019efa114c665252b5e",
    "code/polya_3d_prolate_radial_window_proof.py": "2c607f8668bcc379535c3f887be04cd99eaaf6236889c4fcc11a7f14fa9e267a",
    "code/polya_3d_prolate_osc_tail_proof.py": "b6e88cecaf9630ecf02aab66917bee0625a9b90357d037bdecb6066c16db6d00",
    "code/polya_3d_prolate_langer_shift_proof.py": "8139c0a23c425af88f64e92924161d6ff7dae715e3bd3aebecb556d747d21248",
    "code/polya_3d_prolate_nb3_center_check.py": "baf13efb5fc52a5e521be277026918ba5dcef5cc21e9d3111db8c6a8d942b67e",
    "code/polya_3d_prolate_tau_y_identity_proof.py": "7a296cf0892795d5d33bf593a7fd57faa907d7aa50d6fc00541badf290cf52d8",
    "code/polya_3d_prolate_radial_curvature_proof.py": "cd672fdc731f53e068f00a949e8da0183bae626a078670cf0614455afbfdf13d",
    "code/polya_3d_prolate_region4c_tail_proof.py": "fb945bed1f9aee822bd5b2e123ca5a21c815d47ab7486cc35aa319022f33bb38",
    "code/polya_3d_prolate_tv_cert.c": "c0da5ddad98748b0e225db0c4b459cae4e6a0dc1f0813ab457d35535dc225e89",
    "code/polya_3d_prolate_tv_cert.py": "0b87608cd4399473be2fac829fb96bf3ddbde1e5b3a8684ed50b18a8413aa593",
    "results/polya_3d_prolate_lemmas12_iv_cert.json": "2d6fe9d0ce993079a4383e1e18a8b362e0c3ecdab2fa000a842ed594f4c7d52c",
    "results/polya_3d_prolate_endpoints_iv_cert.json": "a096e96191cd1194e33d5b256fdfee8a1cdeefa4ab5c4c6bf901f4679d500350",
    "results/polya_3d_prolate_hf_iv_cert.json": "8f60d384b732f6671ffb6c668a6302accf873d41de4669fe2c813cb337046151",
    "results/polya_3d_prolate_compact_grid_cert.json": "0e1b4c99432b1d5155c5c3b583cd8dc79839db6e2812078c82aac03d4fdbca5d",
    "results/polya_3d_prolate_compact_grid_delta.json": "3020bec21abc572b50af199ffc294109b70ac1c517cfec064d768d1eb041bc42",
    "results/polya_3d_prolate_c99_crosscheck_iv.json": "6df9f30bf350a49394c70fd887359b37408384433458e22de13de3741ee7ae56",
    "results/polya_3d_prolate_osc_iv_cert.json": "ae516ad1e684c569b60c52852625cddb5b8566c88dbccd437c72151bee02bddc",
    "results/polya_3d_prolate_osc_crosscheck_iv.json": "4cee2b0d94bd99d5e298b338cff89b64e6be9ac526797ec106a56c3c157e7791",
    "results/polya_3d_prolate_tv_cert.json": "1514ef5a59a236df124f63705e28410a12254b3bd201943330565190f4ef5058",
    "code/polya_3d_prolate_lemma35_windows_cert.c": "1edbaa4c011f7da4688daae2a96d25e2463949dfe4460936379e4293fce5f7c4",
    "code/polya_3d_prolate_lemma36_riccati_cert.c": "c269fd4a82b1aaf12137282147cad3cdfcc10f97112bac96c5e0b4ae9633cd1a",
    "code/polya_3d_prolate_lemma37_angular_floor_cert.c": "002fa45b15d33506ec893c8010ab0c6298a73c9ac38df5f35a0c0308e99cc116",
    "code/polya_3d_prolate_defect_cert.c": "764f3faadd2c6dc37ab3fbbf11c5f580083fd19607249a184da6891e5617d556",
    "code/build_certs.sh": "182d455a1e0acc73723837241a6af2405f3bb974fb6e66ec7f3fb0a666da7a82",
    "code/polya_3d_prolate_prop34_delta_identity_proof.py": "4d992364d8b495c0a193e5dfe4fc741eb36cc9c984a8e606e032967f99fdb187",
    "code/polya_3d_prolate_bottom_state_identity_proof.py": "0bf5a823e61dab2ef8eb4a7b125e58dc10cc100864f39c2fc8f1968f7cd5a94b",
    "results/polya_3d_prolate_lemma35_windows_cert.json": "90f82e84b67684526988984250129395adb58dbe61ad234f53431731423c29bc",
    "results/polya_3d_prolate_lemma36_riccati_cert.json": "727e9fe13ba3fb6773bfa234f96d01f0ec95ddafb6d86090d73b048706d1b531",
    "results/polya_3d_prolate_lemma37_angular_floor_cert.json": "0156dad4f217b5d6b9f61105dc13135134df31a9f6b88b93dd2b2f254a1197a6",
    "results/polya_3d_prolate_defect_cert.json": "f1b4683f3c0cf97074fa21bf257aa55eb396bccffa3622a3afae233b5a5c99ed",
}


# Standalone exact proof scripts (SymPy / Fraction / mpmath.iv), each SHA-256 pinned above and
# re-executed under --strict with `python3 -O`; any nonzero exit fails the audit (fail closed).
PROOF_SCRIPTS = [
    "code/verify_near_zero_identity.py",
    "code/polya_3d_prolate_osc_tail_proof.py",
    "code/polya_3d_prolate_radial_window_proof.py",
    "code/polya_3d_prolate_angular_window_proof.py",
    "code/polya_3d_prolate_langer_shift_proof.py",
    "code/polya_3d_prolate_nb3_center_check.py",
    "code/polya_3d_prolate_tau_y_identity_proof.py",
    "code/polya_3d_prolate_radial_curvature_proof.py",
    "code/polya_3d_prolate_region4c_tail_proof.py",
    "code/polya_3d_prolate_tv_cert.py",
    "code/polya_3d_prolate_prop34_delta_identity_proof.py",
    "code/polya_3d_prolate_bottom_state_identity_proof.py",
]


def run_proof_scripts():
    print("=== 4. STANDALONE PROOF SCRIPTS (python3 -O, fail closed) ===")
    for rel in PROOF_SCRIPTS:
        require(rel in PINNED_SHA256 and PINNED_SHA256[rel], f"Proof script {rel} not SHA-256 pinned")
        f = ROOT / rel
        require(f.exists(), f"Missing proof script {rel}")
        require(sha256_file(f) == PINNED_SHA256[rel], f"SHA-256 mismatch for proof script {rel}")
        r = subprocess.run([sys.executable, "-O", str(f)], cwd=str(CODE_DIR), capture_output=True, text=True)
        require(r.returncode == 0, f"Proof script {rel} exited {r.returncode}:\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
        print(f"  PASS: {rel}")
    return {rel: "exit 0" for rel in PROOF_SCRIPTS}


def check_pins(strict: bool) -> None:
    unpinned = []
    for rel, want in PINNED_SHA256.items():
        f = ROOT / rel
        require(f.exists(), f"Missing pinned file {rel}")
        got = sha256_file(f)
        if not want:
            unpinned.append(rel)
            print(f"  UNPINNED: {rel} sha256={got}")
        else:
            require(got == want, f"SHA-256 mismatch for {rel}: got {got}, pinned {want}")
    if unpinned:
        require(not strict, f"--strict: {len(unpinned)} artifact(s) UNPINNED")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def audit_lean():
    print("=== 1. LEAN 4 (v4.36.0) ZERO-MATHLIB BUILD & AXIOM AUDIT ===")
    lean_files = sorted(LEAN_DIR.rglob("*.lean"))
    require(len(lean_files) >= 5, f"Expected >= 5 .lean files, found {len(lean_files)}")
    for lf in lean_files:
        txt = lf.read_text()
        require("sorry" not in txt, f"Forbidden 'sorry' found in {lf}")
        require("native_decide" not in txt, f"Forbidden 'native_decide' found in {lf}")
        require(re.search(r"^\s*axiom\s+", txt, re.M) is None, f"Forbidden custom axiom in {lf}")

    # Rebuild Polya3D cleanly and capture #print axioms output
    proc = subprocess.run(
        ["lake", "build", "--no-ansi"],
        cwd=str(LEAN_DIR),
        capture_output=True,
        text=True,
    )
    require(proc.returncode == 0, f"lake build failed:\n{proc.stdout}\n{proc.stderr}")
    # Also run lean directly on Polya3D.lean to always capture #print axioms even when cached!
    lean_env = subprocess.check_output(["lake", "env", "printenv", "LEAN_PATH"], cwd=str(LEAN_DIR), text=True).strip()
    proc2 = subprocess.run(
        ["lake", "env", "lean", "Polya3D.lean"],
        cwd=str(LEAN_DIR),
        capture_output=True,
        text=True,
    )
    require(proc2.returncode == 0, f"lean Polya3D.lean failed:\n{proc2.stdout}\n{proc2.stderr}")
    out = proc2.stdout + "\n" + proc2.stderr

    found = {}
    for line in out.splitlines():
        m1 = re.search(r"'([^']+)' does not depend on any axioms", line)
        if m1:
            found[m1.group(1)] = []
        m2 = re.search(r"'([^']+)' depends on axioms: \[([^\]]*)\]", line)
        if m2:
            axs = [a.strip() for a in m2.group(2).split(",") if a.strip()]
            found[m2.group(1)] = axs

    for thm in EXPECTED_LEAN_THEOREMS:
        require(thm in found, f"Missing theorem axiom printout for {thm}")
        for ax in found[thm]:
            require(ax in ALLOWED_AXIOMS, f"Disallowed axiom '{ax}' in {thm}")
    proc3 = subprocess.run(
        ["lake", "env", "leanchecker", "Polya3D"],
        cwd=str(LEAN_DIR),
        capture_output=True,
        text=True,
    )
    require(proc3.returncode == 0, f"leanchecker Polya3D failed:\n{proc3.stdout}\n{proc3.stderr}")
    print(f"  PASS: All {len(EXPECTED_LEAN_THEOREMS)} Lean 4 theorems verified (zero sorry, standard axioms only, leanchecker exit 0).")
    return found


def audit_c99_one(src: Path, tag: str, use_omp: bool = True, args=None):
    require(src.exists(), f"Missing {src}")
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    bin_o2 = SCRATCH_DIR / f"audit_{tag}_o2"
    bin_o0 = SCRATCH_DIR / f"audit_{tag}_o0"
    flags = ["-std=c99", "-frounding-math", "-fno-fast-math", "-ffp-contract=off",
             "-mno-fma", "-fno-builtin", f"-I{CODE_DIR}"]
    if use_omp:
        flags.append("-fopenmp")
    for opt, out_b in (("-O2", bin_o2), ("-O0", bin_o0)):
        r = subprocess.run(["gcc", opt, *flags, str(src), "-o", str(out_b)], capture_output=True, text=True)
        require(r.returncode == 0, f"gcc {opt} failed:\n{r.stderr}")
        dyn = subprocess.check_output(["readelf", "-d", str(out_b)], text=True)
        require("libm.so" not in dyn, f"Found libm.so in {src.name} ({opt})!")
        dis = subprocess.check_output(["objdump", "-d", str(out_b)], text=True)
        fma_hits = [ln for ln in dis.splitlines() if re.search(r"\bv?f(n)?m(add|sub)", ln)]
        require(len(fma_hits) == 0, f"Found {len(fma_hits)} FMA instructions in {src.name} ({opt})!")

    cmd_args = list(args) if args is not None else ["--selftest"]
    st_o2 = subprocess.check_output([str(bin_o2), *cmd_args], text=True)
    st_o0 = subprocess.check_output([str(bin_o0), *cmd_args], text=True)
    require(st_o2 == st_o0, f"C99 {src.name}: -O2 and -O0 outputs differ!")
    require(len(st_o2.strip()) > 0, f"C99 {src.name}: empty output")
    h2 = hashlib.sha256(st_o2.encode("utf-8")).hexdigest()
    print(f"  PASS: {src.name} zero-libm (libm=0), FMA=0, -O0 == -O2 byte-identical (sha256={h2[:16]}...).")
    return {"libm_linked": False, "fma_instructions": 0, "o2_equals_o0": True, "compare": "-O0 == -O2", "stdout_sha256": h2}


def audit_c99():
    print("=== 2. C99 ZERO-LIBM DIRECTED-ROUNDING COMPILER & FMA=0 / O0==O2 AUDIT (ALL 7 BINARIES) ===")
    return {
        "compact_grid": audit_c99_one(CODE_DIR / "polya_3d_prolate_certify.c", "cert", use_omp=True, args=["--selftest"]),
        "oscillation": audit_c99_one(CODE_DIR / "polya_3d_prolate_osc_cert.c", "osc", use_omp=True, args=["--selftest"]),
        "tv": audit_c99_one(CODE_DIR / "polya_3d_prolate_tv_cert.c", "tv", use_omp=True, args=["--selftest"]),
        "lemma35_windows": audit_c99_one(CODE_DIR / "polya_3d_prolate_lemma35_windows_cert.c", "l35", use_omp=False, args=[]),
        "lemma36_riccati": audit_c99_one(CODE_DIR / "polya_3d_prolate_lemma36_riccati_cert.c", "l36", use_omp=False, args=[]),
        "lemma37_angular_floor": audit_c99_one(CODE_DIR / "polya_3d_prolate_lemma37_angular_floor_cert.c", "l37", use_omp=False, args=[]),
        "defect": audit_c99_one(CODE_DIR / "polya_3d_prolate_defect_cert.c", "def", use_omp=False, args=[]),
    }


def audit_seams():
    print("=== 3. EXACT RATIONAL SEAM & 7-REGIME COVERAGE AUDIT ===")
    p1 = json.loads((RESULTS_DIR / "polya_3d_prolate_lemmas12_iv_cert.json").read_text())
    p2 = json.loads((RESULTS_DIR / "polya_3d_prolate_endpoints_iv_cert.json").read_text())
    p3 = json.loads((RESULTS_DIR / "polya_3d_prolate_hf_iv_cert.json").read_text())
    p4 = json.loads((RESULTS_DIR / "polya_3d_prolate_compact_grid_cert.json").read_text())
    p4d = json.loads((RESULTS_DIR / "polya_3d_prolate_compact_grid_delta.json").read_text())
    p4x = json.loads((RESULTS_DIR / "polya_3d_prolate_c99_crosscheck_iv.json").read_text())
    posc = json.loads((RESULTS_DIR / "polya_3d_prolate_osc_iv_cert.json").read_text())
    pox = json.loads((RESULTS_DIR / "polya_3d_prolate_osc_crosscheck_iv.json").read_text())

    # Pillar 1: Theorems A & B contiguity
    ra = p1["theorem_A_radial"]["intervals"]
    require(len(ra) >= 20, "Pillar 1 radial intervals too few")
    require(fq(ra[0]["eps_lo"]) == 0 and fq(ra[-1]["eps_hi"]) == 8, "Pillar 1 radial domain mismatch")
    for a, b in zip(ra, ra[1:]):
        require(fq(a["eps_hi"]) == fq(b["eps_lo"]), f"Pillar 1 radial gap {a['eps_hi']} vs {b['eps_lo']}")
        require(num(a, "lead_ub") < Fraction(1, 10), f"Pillar 1 radial lead too large: {a}")
    require(num(p1["theorem_A_radial"], "global_max_lead_ub") < Fraction(8, 100), "Pillar 1 radial global_max_lead_ub too large")

    # Pillar 1b: prolate radial window (Lemma 2.4b, profile P_pro, Robin term eps/10). This is the
    # record set the high-frequency certificate actually consumes for prolate (non-ball) strips.
    rp = p1["theorem_A_radial_prolate"]
    rpa = rp["intervals"]
    require(len(rpa) >= 200, "Pillar 1b prolate radial intervals too few")
    require(fq(rpa[0]["eps_lo"]) == 0 and fq(rpa[-1]["eps_hi"]) == 8, "Pillar 1b prolate radial domain mismatch")
    for a, b in zip(rpa, rpa[1:]):
        require(fq(a["eps_hi"]) == fq(b["eps_lo"]), f"Pillar 1b prolate radial gap {a['eps_hi']} vs {b['eps_lo']}")
    for a in rpa:
        require(Fraction(a["lead_ub_str"]) < Fraction(1, 10), f"Pillar 1b prolate radial lead too large: {a}")
        require(Fraction(a["alpha_lb_str"]) > 0, f"Pillar 1b prolate radial alpha not positive: {a}")
    require(Fraction(rp["global_max_lead_ub_str"]) < Fraction(8, 100), "Pillar 1b prolate global_max_lead_ub too large")
    require(Fraction(rp["global_max_lead_ub_str"]) >= max(Fraction(a["lead_ub_str"]) for a in rpa),
            "Pillar 1b prolate global_max_lead_ub below an interval lead")
    require(Fraction(rp["tail_eps_ge_8"]["lead_ub_str"]) < 0, "Pillar 1b prolate eps >= 8 tail lead not negative")

    b1 = p1["theorem_B_angular"]["B1_tstar_ge_1_3"]
    # For m >= 1, zdot_ang >= (2/sqrt(3))^{1/3} => eps_ang = 2/zdot_ang <= 1.9064 < 2.0
    require(fq(b1[0]["eps_lo"]) == 0 and fq(b1[-1]["eps_hi"]) >= 2, "Pillar 1 B1 domain mismatch")
    for a, b in zip(b1, b1[1:]):
        require(fq(a["eps_hi"]) == fq(b["eps_lo"]), "Pillar 1 B1 gap")
    for a in b1:
        require(num(a, "half_lead_ub") < Fraction(1, 4), f"Pillar 1 B1 half-lead too large: {a}")
    # B1 on t* >= 1/8 is used for m >= 4: zdot^3 >= (2/7) * 4^2 = 32/7, and eps = 2/zdot <= 7/5
    # holds iff zdot^3 >= (10/7)^3 = 1000/343.
    require(Fraction(2, 7) * 16 >= Fraction(1000, 343), "B1 (t* >= 1/8) eps domain does not reach m >= 4")
    b1_8 = p1["theorem_B_angular"]["B1_tstar_ge_1_8"]
    require(len(b1_8) == 17, f"Pillar 1 B1_1_8 expected 17 intervals, got {len(b1_8)}")
    require(fq(b1_8[0]["eps_lo"]) == 0 and fq(b1_8[-1]["eps_hi"]) >= Fraction(7, 5), "Pillar 1 B1_1_8 domain mismatch")
    for a, b in zip(b1_8, b1_8[1:]):
        require(fq(a["eps_hi"]) == fq(b["eps_lo"]), "Pillar 1 B1_1_8 gap")
    for a in b1_8:
        require(num(a, "alpha_lb") > 0, f"Pillar 1 B1_1_8 alpha_lb <= 0: {a}")

    # B2 windows must start at or below the a-floor a >= 2 (1 - t*) I^{2/3}, where I is the
    # non-circular harmonic cutoff lower bound from the oscillation cross-check (k >= 1).
    nc = pox["noncircular_B2_harmonic_cutoff"]
    i13 = num(nc, "I_theta_k_ge_1_noncircular_lb")
    i18 = num(nc, "I_theta_k_ge_1_noncircular_1_8_lb")
    require(i13 > 1 and i18 > 1, "Non-circular harmonic cutoff I_theta <= 1")
    # Exact test a_lo <= 2 (1 - t*) I^{2/3}  <=>  (a_lo / (2 (1 - t*)))^3 <= I^2 (all positive),
    # with I the certified lower bound: a smaller I only lowers the floor, so this is conservative.
    def below_floor(a_lo, tstar, i_lb):
        c = fq(a_lo) / (2 * (1 - tstar))
        return c > 0 and c ** 3 <= i_lb ** 2
    floor_cubed_13 = (Fraction(4, 3) ** 3) * (i13 ** 2)
    floor_cubed_18 = (Fraction(7, 4) ** 3) * (i18 ** 2)
    b2 = p1["theorem_B_angular"]["B2_tstar_lt_1_3"]
    require(below_floor(b2[0]["a_lo"], Fraction(1, 3), i13) and fq(b2[-1]["a_hi"]) == 15,
            f"Pillar 1 B2 domain mismatch: a_lo={b2[0]['a_lo']} vs a^3 <= {floor_cubed_13}")
    for a, b in zip(b2, b2[1:]):
        require(fq(a["a_hi"]) == fq(b["a_lo"]), "Pillar 1 B2 gap")
    require(num(p1["theorem_B_angular"]["B2_tail_a_ge_15"], "alpha_lb") > 0, "Pillar 1 B2 tail invalid")
    b2_8 = p1["theorem_B_angular"]["B2_tstar_le_1_8"]
    require(len(b2_8) == 9, f"Pillar 1 B2_1_8 expected 9 intervals, got {len(b2_8)}")
    require(below_floor(b2_8[0]["a_lo"], Fraction(1, 8), i18) and fq(b2_8[-1]["a_hi"]) == 15,
            f"Pillar 1 B2_1_8 domain mismatch: a_lo={b2_8[0]['a_lo']} vs a^3 <= {floor_cubed_18}")
    for a, b in zip(b2_8, b2_8[1:]):
        require(fq(a["a_hi"]) == fq(b["a_lo"]), "Pillar 1 B2_1_8 gap")
    for a in b2 + b2_8:
        require(num(a, "alpha_lb") > 0, f"Pillar 1 B2 alpha_lb <= 0: {a}")
    require(num(p1["theorem_B_angular"]["B2_1_8_tail_a_ge_15"], "alpha_lb") > 0, "Pillar 1 B2_1_8 tail invalid")

    # Oscillation constants (C99) and their 50-digit cross-check
    require(posc["status"] == "CERTIFIED", "Oscillation C99 cert not CERTIFIED")
    osc_consts = {
        "C_osc_bessel_ub": num(posc["bessel_osc"], "C_osc_bessel_ub"),
        "C_osc_rad_ub": num(posc["radial_prolate_osc"], "C_osc_rad_ub"),
        "C_osc_B2_ub": num(posc["angular_B2_osc_half"], "C_osc_B2_ub"),
        "C_osc_B2_1_8_ub": num(posc["angular_B2_osc_half"], "C_osc_B2_1_8_ub"),
        "C_osc_B1_ub": num(posc["angular_B1_osc_half"], "C_osc_B1_ub"),
        "C_osc_B1_1_8_ub": num(posc["angular_B1_osc_half"], "C_osc_B1_1_8_ub"),
    }
    for k, v in osc_consts.items():
        require(0 < v < 1, f"Oscillation constant {k}={v} out of range")
    require(pox["status"] == "CERTIFIED" and pox["fma_instructions"] == 0 and pox["o2_equals_o0"] is True,
            "Oscillation cross-check metadata invalid")
    require(pox["all_sound"] is True, "Oscillation cross-check not all sound")
    require(len(pox["point_crosschecks"]) > 0 and all(pc["sound"] is True for pc in pox["point_crosschecks"]),
            "Oscillation point cross-check unsound")
    require(num(nc, "alpha_1_lb") > Fraction("2.26"), "Non-circular alpha_1 lower bound too small")
    # k = 0 angular row: certified by the interval Riccati lemma in the HF certificate (the
    # flat-topped-well factor and mu0 table in the oscillation cross-check are historical only).
    k0 = p3["k0_riccati_angular"]
    require(k0["status"] == "CERTIFIED", "k = 0 Riccati angular lemma not CERTIFIED")
    require(Fraction(k0["K_ub_str"]) == Fraction("1.0939682"), "k = 0 Riccati K_ub mismatch")
    require(Fraction(k0["I_lb_min_m4_str"]) >= Fraction("0.4537"), "k = 0 Riccati I_lb minimum too small")

    # Pillar 2: Faber-Krahn, 3D Ball Transfer, Thin-Needle Stack
    ball = p2["small_e_3d_ball"]
    fk_lb = ball["faber_krahn_lb"]
    require(fk_lb > 9.86, f"Faber-Krahn faber_krahn_lb={fk_lb} <= 9.86")

    require(ball["e_max"] == 0.20, "Ball e_max != 0.20")
    # Exact rational check: (49/50)^2 = 2401/2500 > 96/100 = 1 - 0.20^2 => rho >= 49/50 implies e <= 0.20!
    require(Fraction(49, 50) ** 2 > Fraction(1, 1) - Fraction(1, 5) ** 2, "rho=49/50 not inside e <= 0.20")
    lam_ball_max = ball["lam_pro_ceil_lb"]
    require(lam_ball_max > 5790.0 and ball["min_gap_lb"] > 0.0 and ball["min_ratio_lb"] > 1.0, "Ball transfer invalid")

    tn = p2["thin_needle_cylinder_stack"]
    require(tn["rho_thin"] == 0.02 and tn["x_max"] == 500.0, "Thin-needle bounds mismatch")
    require(tn["j01_sq_lb"] > 5.78, "Thin-needle j01^2 <= 5.78")
    require(tn["min_margin_lb"] > 0.0, "Thin-needle margin not positive")

    # Pillar 3: Ball m=0, [HF-3], [HF-1], [HF-2]
    require(p3["ball_m0"]["status"] == "CERTIFIED", "Ball m=0 not certified")
    require(p3["ball_m0"]["min_gap_X_in_0_X_split"] > 0.0, "Ball m=0 [0, X_split] gap <= 0")
    require(p3["ball_m0"]["excess_at_X_split_ub"] < 0.0 and p3["ball_m0"]["deriv_at_X_split_ub"] < 0.0, "Ball m=0 tail invalid")

    hf3 = p3["hf3_thin_needle_tail"]
    require(hf3["status"] == "CERTIFIED" and hf3["monotone_in_x_for_all_x_ge_x0"] is True, "[HF-3] not certified")
    require(hf3["rho_interval"] == "(0, 1/50]" and hf3["x_interval"] == "[500, +inf)", "[HF-3] domain mismatch")
    require(hf3["min_rho_net_over_x_lb"] > 0.0, "[HF-3] margin <= 0")

    hf1_strips = p3["hf1_bulk_continuum"]["strips"]
    hf2_strips = p3["hf2_large_R_tail"]["strips"]
    require(len(hf1_strips) == len(hf2_strips) == 30, "Expected 30 [HF-1]/[HF-2] strips")
    require(Fraction(hf1_strips[0]["rho_lo_frac"]) == Fraction(1, 50), "[HF-1] must start at 1/50")
    require(Fraction(hf1_strips[-1]["rho_hi_frac"]) == Fraction(1, 1), "[HF-1] must end at 1/1")
    lam_tail = p3["hf1_bulk_continuum"]["lam_tail"]
    require(lam_tail == p3["hf2_large_R_tail"]["lam_tail"] == 102400, "lam_tail mismatch")

    for i, (s1, s2) in enumerate(zip(hf1_strips, hf2_strips)):
        require(s1["rho_lo_frac"] == s2["rho_lo_frac"] and s1["rho_hi_frac"] == s2["rho_hi_frac"], f"HF1/HF2 strip {i} mismatch")
        require(s1["min_net_lb"] > 0.0 and s1["lam_end"] == lam_tail, f"HF1 strip {i} invalid")
        require(s2["min_net_over_R2_lb"] > 0.0 and s2["monotone_in_R"] is True, f"HF2 strip {i} invalid")
        if i + 1 < len(hf1_strips):
            require(Fraction(s1["rho_hi_frac"]) == Fraction(hf1_strips[i + 1]["rho_lo_frac"]), f"HF1 gap at strip {i}")
        if Fraction(s1["rho_lo_frac"]) >= Fraction(49, 50):
            require(Fraction(s1["lam_start"]) < num(ball, "lam_pro_ceil_lb"), f"Ball/HF1 gap on strip {i}: {s1['lam_start']} >= {lam_ball_max}")

    # Pillar 4: C99 compact middle grid (27 strips on [1/50, 49/50]) + 50-digit cross-check
    require(p4d["status"] == "CERTIFIED" and p4d["failures"] == 0, "C99 delta bands failed")
    delta_by_strip = {}
    for d in p4d["bands"]:
        require(d["status"] == "CERTIFIED", f"C99 delta band not certified: {d}")
        require(d["strip"] not in delta_by_strip, f"duplicate delta band for strip {d['strip']}")
        require(Fraction(d["lam_lo"]) < Fraction(d["lam_hi"]), f"empty delta band {d}")
        delta_by_strip[d["strip"]] = d
    require(p4["status"] == "CERTIFIED" and p4["failures"] == 0, "C99 compact grid failed")
    c99_strips = p4["strips"]
    require(len(c99_strips) == 27, f"Expected 27 C99 strips, got {len(c99_strips)}")
    require(Fraction(c99_strips[0]["rho_lo_frac"]) == Fraction(1, 50), "C99 must start at 1/50")
    require(Fraction(c99_strips[-1]["rho_hi_frac"]) == Fraction(49, 50), "C99 must end at 49/50")
    for i, cs in enumerate(c99_strips):
        require(cs["failures"] == 0, f"C99 strip {i} failed")
        require(num(cs, "lam_min") <= Fraction("9.86"), f"C99/FK gap on strip {i}")
        require(cs["rho_lo_frac"] == hf1_strips[i]["rho_lo_frac"] and cs["rho_hi_frac"] == hf1_strips[i]["rho_hi_frac"],
                f"C99/HF1 rho mismatch on strip {i}")
        # Coverage top: archived full-grid lam_max, extended by a delta band [lam_lo, lam_hi] when the
        # band starts at or below lam_max (no gap). Delta bands are certified by the same C99 binary
        # in --delta mode, whose box descent stops at lam_lo instead of 9.86.
        top = num(cs, "lam_max")
        if i in delta_by_strip:
            d = delta_by_strip[i]
            require(d["rho_lo_frac"] == cs["rho_lo_frac"] and d["rho_hi_frac"] == cs["rho_hi_frac"], f"C99 delta rho mismatch on strip {i}")
            require(Fraction(d["lam_lo"]) <= top, f"C99 delta band gap on strip {i}: {d['lam_lo']} > {cs['lam_max']}")
            top = max(top, Fraction(d["lam_hi"]))
        require(top >= Fraction(hf1_strips[i]["lam_start"]),
                f"C99/HF1 lam gap on strip {i}: {top} < {hf1_strips[i]['lam_start']}")
        if i + 1 < len(c99_strips):
            require(Fraction(cs["rho_hi_frac"]) == Fraction(c99_strips[i + 1]["rho_lo_frac"]), f"C99 gap at strip {i}")

    # Runtime source-to-JSON consistency check: parse HF1_STRIPS[27] directly from C99 source!
    c99_src = (CODE_DIR / "polya_3d_prolate_certify.c").read_text()
    c_entries = re.findall(r"\{\s*(\d+),\s*(\d+),\s*(\d+),\s*(\d+),\s*([0-9.]+)\s*\}", c99_src)
    require(len(c_entries) == 27, f"Expected 27 HF1_STRIPS entries in C99 source, found {len(c_entries)}")
    for i, (plo, qlo, phi, qhi, lmax) in enumerate(c_entries):
        require(Fraction(int(plo), int(qlo)) == Fraction(hf1_strips[i]["rho_lo_frac"]), f"C99 source strip {i} rho_lo mismatch")
        require(Fraction(int(phi), int(qhi)) == Fraction(hf1_strips[i]["rho_hi_frac"]), f"C99 source strip {i} rho_hi mismatch")
        src_top = Fraction(lmax)
        if i in delta_by_strip:
            src_top = max(src_top, Fraction(delta_by_strip[i]["lam_hi"]))
        require(src_top >= Fraction(hf1_strips[i]["lam_start"]), f"C99 source strip {i} lam_start {lmax} (+delta) < HF1 {hf1_strips[i]['lam_start']}")
        require(Fraction(lmax) == num(c99_strips[i], "lam_max"), f"C99 source strip {i} lam_max != C99 JSON")

    require(p4x["status"] == "CERTIFIED" and p4x["all_sound"] is True, "50-digit cross-check failed")
    require(p4x["points_checked"] == 8 and p4x["fma_instructions"] == 0 and p4x["o2_equals_o0"] is True, "Cross-check metadata invalid")

    print("  PASS: ALL 7 regimes cover (rho, lam) in (0, 1] x [0, +inf) with ZERO gaps!")
    return {
        "faber_krahn_lam1_lb": fk_lb,
        "thin_needle_x_seam": 500,
        "ball_lam_max": lam_ball_max,
        "hf1_max_lam_on_ball": p3["hf1_bulk_continuum"]["max_lam_start_on_0_98_to_1_00"],
        "c99_total_sub_strips": p4["total_sub_strips"],
        "c99_total_boxes": p4["total_boxes"],
        "c99_delta_bands": {str(k): [v["lam_lo"], v["lam_hi"]] for k, v in sorted(delta_by_strip.items())},
        "c99_delta_total_boxes": p4d["total_boxes"],
        "hf1_total_2d_rects": p3["hf1_bulk_continuum"]["total_2d_rects"],
        "lam_tail": lam_tail,
        "oscillation_constants_ub": {k: float(v) for k, v in osc_consts.items()},
        "noncircular_I_theta_lb": {"tstar_le_1_3": float(i13), "tstar_le_1_8": float(i18)},
        "B2_a_floor_cubed": {"tstar_le_1_3_str": str(floor_cubed_13), "tstar_le_1_8_str": str(floor_cubed_18)},
    }


def main():
    argv = sys.argv[1:]
    if "--pin" in argv:
        for rel in PINNED_SHA256:
            f = ROOT / rel
            require(f.exists(), f"Missing pinned file {rel}")
            print(f'    "{rel}": "{sha256_file(f)}",')
        return
    strict = "--strict" in argv
    no_write = "--no-write" in argv
    lean_axioms = audit_lean()
    c99_audit = audit_c99()
    seams = audit_seams()
    proofs = run_proof_scripts() if strict else {}

    # SHA-256 manifest of all proof artifacts
    pinned_files = [
        LEAN_DIR / "lean-toolchain",
        LEAN_DIR / "lakefile.toml",
        LEAN_DIR / "Polya3D.lean",
        LEAN_DIR / "Polya3D" / "OrderedField.lean",
        LEAN_DIR / "Polya3D" / "SchwarzianSOS.lean",
        LEAN_DIR / "Polya3D" / "LegendreAndAbel.lean",
        LEAN_DIR / "Polya3D" / "RegimeAssembly.lean",
        CODE_DIR / "iv_zerolibm.h",
        CODE_DIR / "c99_zerolibm_cert.json",
        CODE_DIR / "polya_3d_prolate_lemmas12_cert.py",
        CODE_DIR / "polya_3d_prolate_endpoints_cert.py",
        CODE_DIR / "polya_3d_prolate_hf_iv_cert.py",
        CODE_DIR / "polya_3d_prolate_certify.c",
        CODE_DIR / "polya_3d_prolate_c99_crosscheck_iv.py",
        CODE_DIR / "polya_3d_prolate_osc_cert.c",
        CODE_DIR / "polya_3d_prolate_osc_crosscheck_iv.py",
        CODE_DIR / "polya_3d_prolate_tv_cert.c",
        CODE_DIR / "polya_3d_prolate_tv_cert.py",
        CODE_DIR / "verify_all_seams_3d.py",
        RESULTS_DIR / "polya_3d_prolate_lemmas12_iv_cert.json",
        RESULTS_DIR / "polya_3d_prolate_endpoints_iv_cert.json",
        RESULTS_DIR / "polya_3d_prolate_hf_iv_cert.json",
        RESULTS_DIR / "polya_3d_prolate_compact_grid_cert.json",
        RESULTS_DIR / "polya_3d_prolate_compact_grid_delta.json",
        RESULTS_DIR / "polya_3d_prolate_c99_crosscheck_iv.json",
        RESULTS_DIR / "polya_3d_prolate_osc_iv_cert.json",
        RESULTS_DIR / "polya_3d_prolate_osc_crosscheck_iv.json",
        RESULTS_DIR / "polya_3d_prolate_tv_cert.json",
        CODE_DIR / "polya_3d_prolate_lemma35_windows_cert.c",
        CODE_DIR / "polya_3d_prolate_lemma36_riccati_cert.c",
        CODE_DIR / "polya_3d_prolate_lemma37_angular_floor_cert.c",
        CODE_DIR / "polya_3d_prolate_defect_cert.c",
        CODE_DIR / "build_certs.sh",
        RESULTS_DIR / "polya_3d_prolate_lemma35_windows_cert.json",
        RESULTS_DIR / "polya_3d_prolate_lemma36_riccati_cert.json",
        RESULTS_DIR / "polya_3d_prolate_lemma37_angular_floor_cert.json",
        RESULTS_DIR / "polya_3d_prolate_defect_cert.json",
    ]
    print("=== SHA-256 PIN CHECK ===")
    check_pins(strict)
    manifest = {}
    for pf in pinned_files:
        require(pf.exists(), f"Missing pinned file {pf}")
        manifest[str(pf.relative_to(ROOT))] = sha256_file(pf)

    report = {
        "audit": "polya_3d_prolate_seam_audit",
        "status": "ALL_SEAMS_VERIFIED",
        "lean_theorems_verified": len(lean_axioms),
        "lean_axioms": lean_axioms,
        "c99_audit": c99_audit,
        "seams": seams,
        "proof_scripts": proofs,
        "sha256_manifest_count": len(manifest),
        "sha256_manifest": manifest,
    }
    out_path = RESULTS_DIR / "polya_3d_prolate_seam_audit.json"
    if not no_write:
        out_path.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\n=== ALL SEAMS & {len(manifest)}/{len(pinned_files)} SHA-256 ARTIFACTS VERIFIED! ===")
    if not no_write:
        print(f"Saved audit report to {out_path}")


if __name__ == "__main__":
    main()
