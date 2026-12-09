#!/usr/bin/env python3
"""
Pillar 3: Complete Zero-Gap Outward-Rounded mpmath.iv High-Frequency Certifier for 3D Prolate Spheroids
  - [Ball-m0]: N_{m=0}(X^2; B_1) <= X^2 / 8 for ALL X >= 0 (Pillar 2 spherical Bessel zeros on [0, 45] + elementary l=0,1 separation and the FLPS Bessel count bound (Prop. 3.1) for l >= 2 on [45, inf); Theorem A is not used here)
  - [HF-1]:    rho in [0.020, 1.000] x [lam_low(rho), 320^2 = 102400]   (contiguous 2D outward-rounded rectangles)
  - [HF-2]:    rho in [0.020, 1.000] x [320^2 = 102400, +inf)           (monotone-in-R infinite tail: Net/R^2 > 0 & increasing)
  - [HF-3]:    rho in (0, 0.020]     x [500 * rho^{-2/3}, +inf) (uniform-in-rho thin-needle infinite tail!)

All arithmetic uses outward-rounded mpmath.iv (iv.dps = 30), exact Fraction strip endpoints,
exact Gauss AGM for K(m), zero-extension Jensen/TV top-row elimination,
the proved window base and exact turning point root bound for the bottom strip (blueprint Sec. 4 (5), (6)),
and Abel summation for the discrete bottom strip.
The Abel TV term uses the proved C99 interval bound I_ub >= sup rho int_0^1 V_rho
(polya_3d_prolate_tv_cert.c, results/polya_3d_prolate_tv_cert.json, blueprint Sec. 4 (5)).
"""
import json
import math
import multiprocessing
import os
from fractions import Fraction
from pathlib import Path
import mpmath
from mpmath import iv

iv.dps = 30

RESULTS_DIR = Path(__file__).resolve().parent.parent / "results"



def require(cond, msg="certification check failed"):
    """Certification check that survives python3 -O (unlike assert)."""
    if not cond:
        raise RuntimeError(msg)


def iv_atan(x):
    """Rigorous enclosure of atan(x) for an iv interval x (mpmath.iv has no atan).
    A 50-digit mp.atan value is only used to propose candidate endpoints c_lo, c_hi (shifted
    outward by 1e-20); each candidate is then CERTIFIED with iv.tan, which is outward-rounded,
    using strict monotonicity of tan on (-pi/2, pi/2):
        tan(c_lo) <= x.a  =>  c_lo <= atan(x.a),     tan(c_hi) >= x.b  =>  c_hi >= atan(x.b).
    If either certificate fails (or tan crosses a pole) a RuntimeError is raised."""
    import mpmath as _mp
    old = _mp.mp.dps
    _mp.mp.dps = 50
    try:
        y_lo = _mp.atan(_mp.mpf(x.a)) - _mp.mpf("1e-20")
        y_hi = _mp.atan(_mp.mpf(x.b)) + _mp.mpf("1e-20")
        c_lo = iv.mpf(_mp.nstr(y_lo, 40)).a
        c_hi = iv.mpf(_mp.nstr(y_hi, 40)).b
    finally:
        _mp.mp.dps = old
    require(iv.tan(iv.mpf(c_lo)).b <= x.a, f"iv_atan lower certificate failed at {x}")
    require(iv.tan(iv.mpf(c_hi)).a >= x.b, f"iv_atan upper certificate failed at {x}")
    return iv.mpf([c_lo, c_hi])


def frac_to_iv(f: Fraction):
    return iv.mpf(f.numerator) / iv.mpf(f.denominator)


def iv_agm_K(m_iv):
    """Outward-rounded complete elliptic integral K(m) via Gauss AGM for m in [0, 1)."""
    require(m_iv.a >= 0 and m_iv.b < 1, f"Invalid m_iv for K: {m_iv}")

    def K_pt(mv):
        if mv <= 0:
            return iv.pi / iv.mpf(2)
        a = iv.mpf(1)
        b = iv.sqrt(iv.mpf(1) - iv.mpf(mv))
        for _ in range(20):
            an = (a + b) / iv.mpf(2)
            bn = iv.sqrt(a * b)
            a, b = an, bn
            if (a.b - b.a) < 1e-26:
                break
        return iv.pi / (iv.mpf(2) * iv.mpf([b.a, a.b]))

    return iv.mpf([K_pt(m_iv.a).a, K_pt(m_iv.b).b])


def iv_asin_over_e(r_iv):
    """Outward-rounded asin(e)/e with e = sqrt(1 - r^2), for a point-like iv r in (0, 1].
    Series for e^2 < 0.09 (explicit geometric tail), else atan(e/r) (valid since r > 0)."""
    require(r_iv.a > 0 and r_iv.b <= 1, f"asin_over_e needs r in (0, 1], got {r_iv}")
    e2 = iv.mpf(1) - r_iv * r_iv
    if _q(e2.b) < Fraction(9, 100):
        s = iv.mpf(1)
        coeff = iv.mpf(1)
        e2_pow = iv.mpf(1)
        for k in range(1, 25):
            coeff = coeff * iv.mpf(2 * k - 1) / iv.mpf(2 * k)
            e2_pow = e2_pow * e2
            s += coeff * e2_pow / iv.mpf(2 * k + 1)
        tail = (coeff * e2_pow * e2 / (iv.mpf(1) - e2)).b
        return s + iv.mpf([0, tail])
    e_iv = iv.sqrt(e2)
    return iv_atan(e_iv / r_iv) / e_iv


_AREA_CACHE = {}


def iv_surface_area_prolate(rho_iv):
    """Memoised wrapper (the bound depends only on the endpoints of rho_iv)."""
    key = (str(rho_iv.a), str(rho_iv.b))
    if key not in _AREA_CACHE:
        _AREA_CACHE[key] = _iv_surface_area_prolate_uncached(rho_iv)
    return _AREA_CACHE[key]


def _iv_surface_area_prolate_uncached(rho_iv):
    """Outward-rounded enclosure of Area(E_e^pro) / (4*pi) = (1/2) * rho^{2/3} * (1 + A(rho) / rho),
    A(rho) = asin(e)/e, e = sqrt(1 - rho^2), for rho in the interval rho_iv inside (0, 1].
    The two factors are bounded SEPARATELY (no reliance on a joint monotonicity claim):
      - rho^{2/3} is increasing in rho;
      - e is DECREASING in rho and asin(e)/e is increasing in e, so A is DECREASING in rho;
      - 1/rho is decreasing in rho.
    Directionality for a LOWER bound: smallest rho^{2/3} (rho_lo), smallest A (A(rho_hi)),
    largest rho (1/rho_hi). For an UPPER bound: rho_hi^{2/3}, A(rho_lo), 1/rho_lo.
    Hence on each piece [lo, hi]:  lower = (1/2) lo^{2/3} (1 + A(hi)/hi)  and
           upper = (1/2) hi^{2/3} (1 + A(lo)/lo).
    (In the task's convention e(rho) = sqrt(1 - 1/rho^2) the same bound reads
    rho_lo^{2/3} (1 + asin(e)/(e rho_hi)) with e taken at the smallest eccentricity.)
    """
    require(rho_iv.a > 0 and rho_iv.b <= 1, f"rho interval must lie in (0, 1], got {rho_iv}")
    # The separate-factor bound is applied on each of N_SUB geometric sub-intervals and the
    # minimum (maximum) of the sub-interval lower (upper) bounds is returned. This keeps the
    # bound free of any joint monotonicity claim while removing the looseness of a single
    # wide interval.
    N_SUB = 4000
    rlo = iv.mpf(rho_iv.a)
    ratio = iv.exp(iv.log(iv.mpf(rho_iv.b) / rlo) / iv.mpf(N_SUB))
    lower_min = None
    upper_max = None
    lo_pt = mpmath.mpf(rho_iv.a)
    for i in range(N_SUB):
        if i == N_SUB - 1:
            hi_pt = mpmath.mpf(rho_iv.b)
        else:
            hi_pt = (rlo * ratio ** (i + 1)).b   # rounded up; consecutive pieces overlap
        if hi_pt > rho_iv.b:
            hi_pt = mpmath.mpf(rho_iv.b)
        lo_r = iv.mpf(lo_pt)
        hi_r = iv.mpf(hi_pt)
        p_lo = iv.exp((iv.mpf(2) / iv.mpf(3)) * iv.log(lo_r))
        p_hi = iv.exp((iv.mpf(2) / iv.mpf(3)) * iv.log(hi_r))
        A_hi_r = iv_asin_over_e(hi_r)   # smallest A on the piece
        A_lo_r = iv_asin_over_e(lo_r)   # largest A on the piece
        lower = (iv.mpf("0.5") * p_lo * (iv.mpf(1) + A_hi_r / hi_r)).a
        upper = (iv.mpf("0.5") * p_hi * (iv.mpf(1) + A_lo_r / lo_r)).b
        lower_min = lower if lower_min is None else min(lower_min, lower)
        upper_max = upper if upper_max is None else max(upper_max, upper)
        lo_pt = (rlo * ratio ** (i + 1)).a       # rounded down, so pieces cover rho_iv
        if hi_pt >= rho_iv.b:
            break
    return iv.mpf([lower_min, upper_max])


def _q(x):
    """Exact rational value for an exact comparison (Minor 1: no float comparisons).
    JSON bin edges (Python floats) map to the decimal they were certified on, since the producer
    certified each bin on iv.mpf(str(edge)), an outward interval containing that decimal.
    mpmath iv endpoints (degenerate ivmpf) and plain mpf map to their exact binary rational."""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, float):
        return Fraction(repr(x))
    mpi = getattr(x, "_mpi_", None)
    if mpi is not None:
        require(mpi[0] == mpi[1], "_q: non-degenerate interval")
        p_, q_ = mpmath.libmp.to_rational(mpi[0])
        return Fraction(p_, q_)
    p_, q_ = mpmath.libmp.to_rational(x._mpf_)
    return Fraction(p_, q_)


def get_eps_r_nu(nu_iv, p1, osc, is_bessel=False):
    """Outward-rounded upper bound on radial phase lead eps_r(nu) from Pillar 1 Theorem A
    PLUS Pillar 1B Airy-Prufer oscillatory perturbation bound (C_osc / nu).
    Since zdot >= (2*nu^2)^{1/3}, the true eps = 2/zdot can lie ANYWHERE in (0, eps_hi].
    Therefore we take the cumulative maximum over ALL bins with eps_lo < eps_hi (plus the
    first bin [0, 0.05]) and clamp >= 0, using certified outward-rounded strings lead_ub_str.
    """
    if nu_iv.a == 2 and nu_iv.b == 2:
        eps_iv = iv.mpf(1)  # exact: (4 / 2^2)^{1/3} = 1
    else:
        eps_iv = iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log(iv.mpf(4) / (nu_iv * nu_iv)))
    # Prolate radial window (Lemma 2.4b): rate eps = 2 kappa*/zdot* <= (4/nu^2)^{1/3}, profile P_pro,
    # Robin term eps/10 (record set theorem_A_radial_prolate). Bessel: eps = 2/zdot, P_univ, eps/10 term.
    rkey = "theorem_A_radial" if is_bessel else "theorem_A_radial_prolate"
    eps_hi = _q(eps_iv.b)  # exact rational upper endpoint
    best = iv.mpf(0)
    covered_hi = Fraction(0)
    for rec in p1[rkey]["intervals"]:
        if _q(rec["eps_lo"]) == 0 or _q(rec["eps_lo"]) < eps_hi:
            val = iv.mpf(rec["lead_ub_str"])
            if val.b > best.b:
                best = iv.mpf(val.b)
            if _q(rec["eps_hi"]) > covered_hi:
                covered_hi = _q(rec["eps_hi"])
    if eps_hi > covered_hi:
        gmax = iv.mpf(p1[rkey]["global_max_lead_ub_str"])
        if gmax.b > best.b:
            best = iv.mpf(gmax.b)
    c_osc_str = osc["bessel_osc"]["C_osc_bessel_ub_str"] if is_bessel else osc["radial_prolate_osc"]["C_osc_rad_ub_str"]
    eps_osc = iv.mpf(c_osc_str) / iv.mpf(nu_iv.a)
    return iv.mpf((best + eps_osc).b)


def _asin_series_lb(x: Fraction, nterms=40) -> Fraction:
    """Exact lower bound on arcsin(x), 0 < x < 1: truncation of the all-positive Taylor series."""
    tot = Fraction(0)
    coef = Fraction(1)  # (2n)! / (4^n (n!)^2)
    for n in range(nterms):
        tot += coef * x ** (2 * n + 1) / (2 * n + 1)
        coef = coef * (2 * n + 1) / (2 * n + 2)
    return tot


def k0_K_ub():
    """Certify K = tan^2(phi_*)/phi_*^2 <= 1.0939682 at phi_* = arcsin(1/sqrt 8).

    tan^2(phi_*) = 1/7 exactly. phi_* >= arcsin(x) truncated, with x a rational lower bound on 1/sqrt 8
    (arcsin is increasing). tan(phi)/phi is increasing on (0, pi/2), so K bounds tan^2/phi^2 on |phi| <= phi_*.
    """
    x = Fraction(35355339, 100000000)
    require(x * x * 8 < 1, "x must be below 1/sqrt 8")
    phi_lb = _asin_series_lb(x)
    K_exact_ub = Fraction(1, 7) / (phi_lb * phi_lb)
    K_ub = Fraction("1.0939682")
    require(K_exact_ub <= K_ub, f"K = {float(K_exact_ub)} > 1.0939682")
    return K_ub


_K0_CACHE = {}
_K0_TARGET = {}


def k0_riccati_Ilb_min(m):
    """Certified lower bound on min_{c >= 0} I_lb(m, c), I_lb = (sqrt((m+3/2)^2 + c^2) - 3/2) / (2 sqrt(c^2 + K m^2)).

    Bins [c0, c1] of [0, 40 m]: I_lb >= (sqrt(A^2 + c0^2) - 3/2) / (2 sqrt(c1^2 + K m^2)), A = m + 3/2.
    Tail c >= 40 m: sqrt(A^2 + c^2) >= c, and g(c) = (c - 3/2)/sqrt(c^2 + K m^2) has
    g'(c) proportional to K m^2 + 3c/2 > 0, so I_lb >= g(40 m)/2 there.
    Bins are bisected until every bin lower bound reaches the target (float grid min minus 1e-5);
    the returned value is that target, so the float grid only chooses the target and certifies nothing.
    Monotone in m: with s = c/m, eps = 3/(2m), the numerator over m is sqrt((1+eps)^2 + s^2) - eps,
    decreasing in eps, so min_c I_lb(m, .) is nondecreasing in m (used for m >= m_split).
    """
    if m in _K0_CACHE:
        return _K0_CACHE[m]
    require(m >= 4, "k = 0 Riccati branch is for m >= 4")
    K_ub = k0_K_ub()
    K = frac_to_iv(K_ub)
    m_iv = iv.mpf(m)
    A = m_iv + iv.mpf(3) / iv.mpf(2)
    Km2 = K * m_iv * m_iv
    Kf = float(K_ub)

    def f_float(c):
        return (math.sqrt((m + 1.5) ** 2 + c * c) - 1.5) / (2 * math.sqrt(c * c + Kf * m * m))

    C = 40 * m
    grid_min = min(f_float(C * j / 20000) for j in range(20001))
    target = Fraction(math.floor((grid_min - 1e-5) * 1e6), 1000000)
    target_iv = frac_to_iv(target)

    def lb(c0, c1):
        return (iv.sqrt(A * A + frac_to_iv(c0) ** 2) - iv.mpf(3) / iv.mpf(2)) / (
            iv.mpf(2) * iv.sqrt(frac_to_iv(c1) ** 2 + Km2))

    stack = [(Fraction(C * j, 64), Fraction(C * (j + 1), 64)) for j in range(64)]
    nbins = 0
    while stack:
        c0, c1 = stack.pop()
        if lb(c0, c1).a >= target_iv.b:
            nbins += 1
            continue
        require(c1 - c0 > Fraction(1, 10 ** 9), f"k0 bisection stalled at m={m}, c={float(c0)}")
        mid = (c0 + c1) / 2
        stack.append((c0, mid))
        stack.append((mid, c1))
    Cv = iv.mpf(C)
    tail = (Cv - iv.mpf(3) / iv.mpf(2)) / (iv.mpf(2) * iv.sqrt(Cv * Cv + Km2))
    require(tail.a >= target_iv.b, f"k0 tail bound fails at m={m}")
    res = iv.mpf(target_iv.a)
    _K0_CACHE[m] = res
    _K0_TARGET[m] = target
    return res


def get_eps_a_m(m, p1, osc, osc_xchk):
    """Shifted angular error eps_a_sharp(m) = eps_a(m) + 1/(4m), outward rounded.

    Theorem B is stated once, in w = artanh(eta), with the classical action I_cl(Lam) = I(Lam; m^2),
    which is what the Master Net uses: I_cl(Lam_l) >= l + 1/2 - eps_a(m).  The extra 1/(4m) added
    here (the phi-variable Langer shift bound, code/polya_3d_prolate_langer_shift_proof.py) is not
    needed; it is kept as a conservative margin, charged for every m and k (Round 3 referee M1).
    """
    base = _get_eps_a_m_theorem_b(m, p1, osc, osc_xchk)
    shift = iv.mpf(1) / (iv.mpf(4) * iv.mpf(m))
    return iv.mpf((base + shift).b)


def _get_eps_a_m_theorem_b(m, p1, osc, osc_xchk):
    """Outward-rounded upper bound on angular phase error eps_a(m) for ALL k >= 0 (INCLUDING k = 0!)
    from Pillar 1 Theorem B + Pillar 1B Airy-Prufer oscillatory bounds + the k = 0 Riccati lemma:
      - For m in {1, 2, 3}: use t_cut = 1/3 for k >= 1 and trivial I_theta(Lam_{m,m}) > 0 (eps_a <= 0.50) for k = 0.
      - For m >= 4: use t_cut = 1/8!
          * B1 (t* in [1/8, 1), ALL k >= 0): Riccati B1_tstar_ge_1_8 + C_osc_B1_1_8 / m.
          * B2 (t* in (0, 1/8], k >= 1): non-circular bootstrap from I_th >= 1.09, a >= (7/4)*I_th^{2/3},
            Riccati B2_tstar_le_1_8 + C_osc_B2_1_8 / I_th.
          * B2 (t* in (0, 1/8], k = 0): Riccati trial-function lemma, Lambda_0 >= m(m+1) + beta, and the
            harmonic action bound I_theta >= I_lb(m, c), min over c certified in iv (k0_riccati_Ilb_min).
    Note: the Riccati, Airy-Prufer and bootstrap ingredients all work in w = artanh(eta) with the classical
    action, so this is already the classical-action error; get_eps_a_m adds 1/(4m) only as a margin.
    """
    nc = osc_xchk["noncircular_B2_harmonic_cutoff"]
    if m < 4:
        # t_cut = 1/3 for k >= 1, and trivial 0.50 for k = 0
        zdot = iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log((iv.mpf(2) / iv.sqrt(3)) * iv.mpf(m * m)))
        eps_hi = _q((iv.mpf(2) / zdot).b)
        b1_half_max = iv.mpf(0)
        covered_hi = Fraction(0)
        for rec in p1["theorem_B_angular"]["B1_tstar_ge_1_3"]:
            if _q(rec["eps_lo"]) <= eps_hi:
                val = iv.mpf(rec["half_lead_ub_str"])
                if val.b > b1_half_max.b:
                    b1_half_max = iv.mpf(val.b)
                if _q(rec["eps_hi"]) > covered_hi:
                    covered_hi = _q(rec["eps_hi"])
        require(eps_hi <= covered_hi)
        c_osc_b1 = iv.mpf(osc["angular_B1_osc_half"]["C_osc_B1_ub_str"])
        b1 = iv.mpf(2) * (b1_half_max + c_osc_b1 / iv.mpf(m))

        I_lb = iv.mpf(nc["I_theta_k_ge_1_noncircular_lb_str"])
        c_osc_b2 = iv.mpf(osc["angular_B2_osc_half"]["C_osc_B2_ub_str"])
        b2 = iv.mpf(10)
        for _ in range(5):
            a_lb = (iv.mpf(4) / iv.mpf(3)) * iv.exp((iv.mpf(2) / iv.mpf(3)) * iv.log(I_lb))
            b2_half_max = iv.mpf(p1["theorem_B_angular"]["B2_tail_a_ge_15"]["half_lead_ub_str"])
            covered_lo = Fraction(15)
            a_lb_q = _q(a_lb.a)
            for rec in p1["theorem_B_angular"]["B2_tstar_lt_1_3"]:
                if _q(rec["a_hi"]) > a_lb_q:
                    val = iv.mpf(rec["half_lead_ub_str"])
                    if val.b > b2_half_max.b:
                        b2_half_max = iv.mpf(val.b)
                    if _q(rec["a_lo"]) < covered_lo:
                        covered_lo = _q(rec["a_lo"])
            require(a_lb_q >= covered_lo)
            b2 = iv.mpf(2) * (b2_half_max + c_osc_b2 / I_lb)
            I_new = iv.mpf("1.5") - b2
            if I_new.a > I_lb.a:
                I_lb = iv.mpf(I_new.a)
        return iv.mpf(max(iv.mpf("0.50").b, b1.b, b2.b))

    # m >= 4: use t_cut = 1/8!
    # 1. B1 (t* in [1/8, 1), ALL k >= 0): zdot >= (2/7)^{1/3} * m^{2/3}
    zdot_18 = iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log((iv.mpf(2) / iv.mpf(7)) * iv.mpf(m * m)))
    eps_hi_18 = _q((iv.mpf(2) / zdot_18).b)
    b1_half_max = iv.mpf(0)
    covered_hi = Fraction(0)
    for rec in p1["theorem_B_angular"]["B1_tstar_ge_1_8"]:
        if _q(rec["eps_lo"]) <= eps_hi_18:
            val = iv.mpf(rec["half_lead_ub_str"])
            if val.b > b1_half_max.b:
                b1_half_max = iv.mpf(val.b)
            if _q(rec["eps_hi"]) > covered_hi:
                covered_hi = _q(rec["eps_hi"])
    require(eps_hi_18 <= covered_hi, f"B1_1_8 eps_hi={float(eps_hi_18)} > {float(covered_hi)} at m={m}")
    c_osc_b1_18 = iv.mpf(osc["angular_B1_osc_half"]["C_osc_B1_1_8_ub_str"])
    b1 = iv.mpf(2) * (b1_half_max + c_osc_b1_18 / iv.mpf(m))

    # 2. B2 (t* in (0, 1/8], k >= 1): non-circular bootstrap with a >= 2*(1 - 1/8)*I_th^{2/3} = (7/4)*I_th^{2/3}!
    I_lb = iv.mpf(nc["I_theta_k_ge_1_noncircular_1_8_lb_str"])
    c_osc_b2_18 = iv.mpf(osc["angular_B2_osc_half"]["C_osc_B2_1_8_ub_str"])
    b2_kge1 = iv.mpf(10)
    for _ in range(5):
        a_lb = (iv.mpf(7) / iv.mpf(4)) * iv.exp((iv.mpf(2) / iv.mpf(3)) * iv.log(I_lb))
        b2_half_max = iv.mpf(p1["theorem_B_angular"]["B2_1_8_tail_a_ge_15"]["half_lead_ub_str"])
        covered_lo = Fraction(15)
        a_lb_q = _q(a_lb.a)
        for rec in p1["theorem_B_angular"]["B2_tstar_le_1_8"]:
            if _q(rec["a_hi"]) > a_lb_q:
                val = iv.mpf(rec["half_lead_ub_str"])
                if val.b > b2_half_max.b:
                    b2_half_max = iv.mpf(val.b)
                if _q(rec["a_lo"]) < covered_lo:
                    covered_lo = _q(rec["a_lo"])
        require(a_lb_q >= covered_lo, f"B2_1_8 a_lb={float(a_lb_q)} < {float(covered_lo)}")
        b2_kge1 = iv.mpf(2) * (b2_half_max + c_osc_b2_18 / I_lb)
        I_new = iv.mpf("1.5") - b2_kge1
        if I_new.a > I_lb.a:
            I_lb = iv.mpf(I_new.a)

    # 3. B2 (t* in (0, 1/8], k = 0): Riccati trial-function lemma (blueprint section 2.5).
    # Lambda_0 >= m(m+1) + beta and I_theta >= I_lb(m, c); the min over c is certified on iv bins.
    I_lb_k0 = k0_riccati_Ilb_min(m)
    b2_k0 = iv.mpf("0.5") - I_lb_k0
    # Dominance: the k = 0 allowance never exceeds the k >= 1 bootstrap allowance, so it does not
    # change eps_a(m); it is still included in the max below.
    require(b2_kge1.a >= b2_k0.b, f"k=0 Riccati allowance {b2_k0.b} exceeds b2_kge1 {b2_kge1.a} at m={m}")
    return iv.mpf(max(b1.b, b2_kge1.b, b2_k0.b))


def certify_ball_m0(p1, p2, osc):
    """
    Certify N_{m=0}(X^2; B_1) <= X^2 / 8 for ALL X >= 0:
      - Part 1 (X in [0, 45]): directly from pure power-series spherical Bessel j_l(r) zeros
        (Sturm spacing >= pi > 0.25 guarantees 100% of zeros in (0, 45] are captured!).
      - Part 2 (X >= 45): exact elementary l=0 (n <= X/pi) and l=1 (tan r = r => r_{1,k} > k*pi + pi/3
        => n <= X/pi - 1/3) separation, plus the FLPS Bessel count bound (Prop. 3.1, eq. (3.2)) on l >= 2 (nu >= 5/2):
          sum_{l >= 2} n_rad(l + 1/2; X) <= X^2/8 - int_0^{3/2} g(nu) dnu - int_0^{delta_B} (h_B(y) - 3/2)_+ dy,
        where int_0^{3/2} g(nu) dnu >= (3/(2*pi))*X - 9/16 (convexity of g) and
        int_0^{delta_B} (h_B(y) - 3/2) dy >= delta_B*(X - 3/2) - c_{1/3}*X^{1/3}!
        Adding l=0,1 gives Excess(X) <= (1/(2*pi) - delta_B)*X + c_{1/3}*X^{1/3} + (11/48 + 3*delta_B/2),
        strictly negative and strictly decreasing for ALL X >= 45!
    """
    from polya_3d_prolate_endpoints_cert import iv_sph_besselj
    old_dps = iv.dps
    iv.dps = 65
    ball_m0_eigs = []
    X_LIM = 45.0
    X_chk = iv.mpf("45.0")
    for l in range(0, 46):
        nu = iv.mpf(l) + iv.mpf("0.5")
        pts = []
        r = max(0.25, l - 0.5)
        while r <= X_LIM + 0.2501:
            rr = r
            for nudge in (0.0, 0.01, -0.01, 0.02):
                cand = rr + nudge
                if cand <= 0:
                    continue
                val = iv_sph_besselj(l, iv.mpf(str(round(cand, 4))))
                if val.a > 0:
                    pts.append((cand, 1))
                    break
                elif val.b < 0:
                    pts.append((cand, -1))
                    break
            else:
                raise RuntimeError(f"Could not certify nonzero sign of j_{l} near {r}")
            r += 0.25
        require(pts[0][1] == 1, f"First grid point for l={l} not positive: {pts[0]}")
        cnt_l = 0
        for (r1, s1), (r2, s2) in zip(pts, pts[1:]):
            require(r2 - r1 < 0.35, "Grid spacing must stay << pi")
            if s1 != s2:
                lo, hi = iv.mpf(str(round(r1, 4))), iv.mpf(str(round(r2, 4)))
                for _ in range(50):
                    mid = (lo + hi) / iv.mpf(2)
                    vm = iv_sph_besselj(l, mid)
                    if (s1 > 0 and vm.a > 0) or (s1 < 0 and vm.b < 0):
                        lo = mid
                    elif (s1 > 0 and vm.b < 0) or (s1 < 0 and vm.a > 0):
                        hi = mid
                    else:
                        break
                if lo.a <= X_LIM:
                    ball_m0_eigs.append((l, lo.a, hi.b))  # exact iv endpoints, no float rounding
                    cnt_l += 1
        if l == 0:
            ub_l = int((X_chk / iv.pi).b)
            require(cnt_l == ub_l)
        elif l == 1:
            ub_l = int((X_chk / iv.pi - iv.mpf(1) / 3).b)
            require(cnt_l <= ub_l)
        elif nu.a < X_LIM:
            require(nu.a > 0)
            s_nu = iv.sqrt(X_chk * X_chk - nu * nu)
            f_B_ub = (s_nu - nu * iv_atan(s_nu / nu)) / iv.pi
            # FLPS, Invent. Math. 234 (2023), Prop. 3.1, eq. (3.2): n <= floor(G + 1/4), no eps_r
            ub_l = int((f_B_ub + iv.mpf("0.25")).b)
            require(cnt_l <= ub_l and ub_l - cnt_l <= 1)
    iv.dps = old_dps
    ball_m0_eigs.sort(key=lambda t: _q(t[1]))
    min_gap_0_X = None
    for idx, (l, r_lo, r_hi) in enumerate(ball_m0_eigs, start=1):
        require(r_lo.a > 0, "ball zero lower bound must be positive")
        gap = (iv.mpf(r_lo) * iv.mpf(r_lo)) / iv.mpf(8) - iv.mpf(idx)  # outward-rounded
        if min_gap_0_X is None or gap.a < min_gap_0_X.a:
            min_gap_0_X = iv.mpf(gap.a)
    require(min_gap_0_X is not None and min_gap_0_X.a > 0, f"Ball m=0 failed on [0, {X_LIM}]: min_gap={min_gap_0_X}")

    # Part 2: X >= 45 via l=0,1 exact separation + FLPS (Invent. Math. 234 (2023), Prop. 3.1,
    # eq. (3.2)) on l >= 2: the Bessel count obeys n <= floor(G + 1/4) with eps_r = 0, so delta_B = 1/4.
    delta_B = iv.mpf("0.25")
    c_lin = iv.mpf(1) / (iv.mpf(2) * iv.pi) - delta_B
    require(c_lin.b < 0, f"Ball m=0 linear coeff not negative: {c_lin}")
    c_13 = (iv.mpf(3) / iv.mpf(5)) * iv.exp((iv.mpf(2) / iv.mpf(3)) * iv.log(iv.mpf(3) * iv.pi / (iv.mpf(2) * iv.sqrt(2)))) * iv.exp((iv.mpf(5) / iv.mpf(3)) * iv.log(delta_B))
    X0 = iv.mpf(45)
    # Check h_B(delta_B) >= X0 - (3*pi*delta_B/(2*sqrt(2)))^{2/3} * X0^{1/3} > 3/2 on [0, delta_B]
    hB_min = X0 - iv.exp((iv.mpf(2) / iv.mpf(3)) * iv.log(iv.mpf(3) * iv.pi * delta_B / (iv.mpf(2) * iv.sqrt(2)))) * iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log(X0))
    require(hB_min.a > 1.5, f"h_B(delta_B) <= 3/2 at X0: {hB_min}")
    c_const = iv.mpf(11) / iv.mpf(48) + (iv.mpf(3) / iv.mpf(2)) * delta_B
    val_at_X0 = c_lin * X0 + c_13 * iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log(X0)) + c_const
    deriv_at_X0 = c_lin + (iv.mpf(1) / iv.mpf(3)) * c_13 * iv.exp((-iv.mpf(2) / iv.mpf(3)) * iv.log(X0))
    require(val_at_X0.b < 0 and deriv_at_X0.b < 0, f"Ball m=0 tail failed at X={X0}: val={val_at_X0}, d={deriv_at_X0}")
    return {
        "status": "CERTIFIED",
        "X_split": 45,
        "ball_m0_eigs_le_X_split": len(ball_m0_eigs),
        "min_gap_X_in_0_X_split": float(min_gap_0_X),
        "bessel_count_source": "FLPS Invent. Math. 234 (2023) Prop. 3.1 eq. (3.2), eps_r = 0",
        "delta_B_lb": float(delta_B.a),
        "excess_at_X_split_ub": float(val_at_X0.b),
        "deriv_at_X_split_ub": float(deriv_at_X0.b),
    }


_TV_CERT = {}


def load_tv_cert():
    """Load the C99 TV certificate and check that every double strip contains its Fraction strip."""
    if not _TV_CERT:
        d = json.loads((RESULTS_DIR / "polya_3d_prolate_tv_cert.json").read_text())
        for st in d["hf_strips"] + [dict(d["hf3_strip"], subs=[d["hf3_strip"]])]:
            for sb in st["subs"]:
                require(Fraction(float.fromhex(sb["rl_double_hex"])) <= Fraction(sb["rho_lo"]), "tv cert: rl not rounded down")
                require(Fraction(float.fromhex(sb["rh_double_hex"])) >= Fraction(sb["rho_hi"]), "tv cert: rh not rounded up")
            require(Fraction(st["subs"][0]["rho_lo"]) == Fraction(st["rho_lo"]), "tv cert: sub-strips do not start at rho_lo")
            require(Fraction(st["subs"][-1]["rho_hi"]) == Fraction(st["rho_hi"]), "tv cert: sub-strips do not end at rho_hi")
            for a, b in zip(st["subs"][:-1], st["subs"][1:]):
                require(Fraction(a["rho_hi"]) == Fraction(b["rho_lo"]), "tv cert: sub-strips not contiguous")
            require(float.fromhex(st["I_ub_hex"]) >= max(float.fromhex(sb["I_ub_hex"]) for sb in st["subs"]), "tv cert: I_ub not the max")
        _TV_CERT["hf"] = {
            (frac_to_iv(Fraction(st["rho_lo"])).a, frac_to_iv(Fraction(st["rho_hi"])).b): iv.mpf(float.fromhex(st["I_ub_hex"]))
            for st in d["hf_strips"]
        }
        h3 = d["hf3_strip"]
        _TV_CERT["hf3"] = (Fraction(h3["rho_lo"]), Fraction(h3["rho_hi"]), iv.mpf(float.fromhex(h3["I_ub_hex"])))
    return _TV_CERT


def iv_tv_coeff(rho_iv):
    """Proved Abel TV bound (blueprint Sec. 4 (5)): err_tv <= C_TV * R with C_TV = b_ub I_ub / (4 rho_lo).

    I_ub >= sup_{rho in strip} rho int_0^1 V_rho(t) dt is the C99 interval certificate
    (polya_3d_prolate_tv_cert.c), looked up by the exact Fraction strip endpoints."""
    key = (rho_iv.a, rho_iv.b)
    tv = load_tv_cert()["hf"]
    require(key in tv, f"no TV certificate for strip {rho_iv}")
    rho_lo = iv.mpf(rho_iv.a)
    require(rho_lo.a > 0, "TV coefficient needs rho_lo > 0")
    b_ub = iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log(iv.mpf(rho_iv.b)))
    return b_ub * tv[key] / (iv.mpf(4) * rho_lo)


ONE = iv.mpf(1)
TWO = iv.mpf(2)


def _sinh(x):
    """Enclosure of sinh on an interval (sinh is increasing): endpoint evaluation."""
    lo = (iv.exp(iv.mpf(x.a)) - iv.exp(-iv.mpf(x.a))) / 2
    hi = (iv.exp(iv.mpf(x.b)) - iv.exp(-iv.mpf(x.b))) / 2
    return iv.mpf([lo.a, hi.b])


def _cosh_pos(x):
    """Enclosure of cosh on an interval inside [0, inf) (cosh is increasing there)."""
    require(x.a >= 0, f"_cosh_pos needs x >= 0, got {x}")
    lo = (iv.exp(iv.mpf(x.a)) + iv.exp(-iv.mpf(x.a))) / 2
    hi = (iv.exp(iv.mpf(x.b)) + iv.exp(-iv.mpf(x.b))) / 2
    return iv.mpf([lo.a, hi.b])


def pw(x, p):
    return iv.exp(p * iv.log(x))


def window_base(rho_lo, rho_hi, R_lo, R_hi, t_lo, t_hi, c_d):
    """Window bootstrap (blueprint Sec. 4 (5)).  For a window w in (0, mu0) with
    c_d * (G_w/2)^{2/3} < Delta*(w), every row m in the slab t in [t_lo, t_hi] has
    Delta_m(y) <= (3 pi y)^{2/3} (G_w/2)^{2/3} on 0 <= y <= delta.  Here
      Delta*(w) = sinh w * (2 rho cosh w - (1 + rho^2) sinh w) * (a^2 R^2 + m^2/(rho^2 sinh^2(mu0 - w))),
      G_w/2     = rho^{-1/3} R^2 + m^2 cosh(mu0 - w)/sinh^3(mu0 - w).
    Returns (upper bound on (G_w/2)^{2/3}, w) for the best certified w on a fixed grid, or (None, None)."""
    a_lb = pw(rho_hi, iv.mpf(-2) / 3)
    b_lb = pw(rho_lo, ONE / 3)
    b_ub = pw(rho_hi, ONE / 3)
    mu0_lo = iv.log((ONE + rho_lo) / (ONE - rho_lo)) / TWO
    m_lo = t_lo * b_lb * R_lo
    m_hi = t_hi * b_ub * R_hi
    first = pw(rho_lo, -ONE / 3) * R_hi * R_hi

    def test(wf):
        w = iv.mpf(wf)
        if not (w.b < mu0_lo.a):
            return None
        x = mu0_lo - w
        Gh = first + m_hi * m_hi * _cosh_pos(x) / _sinh(x) ** 3
        base = pw(Gh, TWO / 3)
        P_lo = TWO * rho_lo * _cosh_pos(w) - (ONE + rho_lo * rho_lo) * _sinh(w)
        if not (P_lo.a > 0):
            return None
        if rho_hi.b < 1:
            mu0_hi = iv.log((ONE + rho_hi) / (ONE - rho_hi)) / TWO
            mterm = m_lo * m_lo / (rho_hi * rho_hi * _sinh(mu0_hi - w) ** 2)
        else:
            mterm = iv.mpf(0)
        dstar = _sinh(w) * P_lo * (a_lb * a_lb * R_lo * R_lo + mterm)
        if (c_d * base).b < dstar.a:
            return base
        return None

    # The float prescan only ranks the grid points; every returned bound comes from test(), which is
    # pure interval arithmetic, and any w passing test() is a valid window.  The full grid is the
    # fallback when no ranked candidate certifies.
    W = float(mu0_lo.a)
    grid = [W * (0.98 ** k) for k in range(1, 400)]
    rl, rh = float(rho_lo.a), float(rho_hi.b)
    al, bl, bh = float(a_lb.a), float(b_lb.a), float(b_ub.b)
    mlf, mhf = float(t_lo.a) * bl * float(R_lo.a), float(t_hi.b) * bh * float(R_hi.b)
    ff, cdf = float(first.b), float(c_d.b)
    mu0h = 0.5 * math.log((1 + rh) / (1 - rh)) if rh < 1 else None
    cands = []
    for wf in grid:
        x = W - wf
        if x <= 0:
            continue
        basef = (ff + mhf * mhf * math.cosh(x) / math.sinh(x) ** 3) ** (2.0 / 3.0)
        P = 2 * rl * math.cosh(wf) - (1 + rl * rl) * math.sinh(wf)
        if P <= 0:
            continue
        mt = mlf * mlf / (rh * rh * math.sinh(mu0h - wf) ** 2) if mu0h is not None else 0.0
        if cdf * basef < math.sinh(wf) * P * (al * al * float(R_lo.a) ** 2 + mt):
            cands.append((basef, wf))
    cands.sort()
    for _bf, wf in cands[:6]:
        r = test(wf)
        if r is not None:
            return r, wf
    best = None
    best_w = None
    for wf in grid:
        r = test(wf)
        if r is not None and (best is None or r.b < best.b):
            best, best_w = r, wf
    return best, best_w


def alt_bound(rho_lo, rho_hi, R_lo, R_hi, t_lo, t_hi, delta):
    """Unconditional companion of the window bound (blueprint Sec. 4 (5)): for every w in (0, mu0),
    Delta <= Delta*_ub(w) + (pi y/w)^2.  Returns upper bounds on (dlam_max, int_0^delta dlam dy)."""
    a_ub = pw(rho_lo, iv.mpf(-2) / 3)
    b_ub = pw(rho_hi, ONE / 3)
    mu0_lo = iv.log((ONE + rho_lo) / (ONE - rho_lo)) / TWO
    m_hi = t_hi * b_ub * R_hi
    # Any w in (0, mu0) gives a valid bound, so a float prescan picks the w to evaluate; the returned
    # values are interval upper bounds at the chosen w (best 3 by each criterion).
    W = float(mu0_lo.a)
    rl, rh = float(rho_lo.a), float(rho_hi.b)
    af, mf, Rf, df = float(a_ub.b), float(m_hi.b), float(R_hi.b), float(delta.b)
    sc = []
    for k in range(1, 400):
        wf = W * (0.98 ** k)
        if wf >= W:
            continue
        P = 2 * rh * math.cosh(wf) - (1 + rl * rl) * math.sinh(wf)
        dsf = math.sinh(wf) * P * (af * af * Rf * Rf + mf * mf / (rl * rl * math.sinh(W - wf) ** 2))
        sc.append((dsf + (math.pi * df / wf) ** 2, df * dsf + math.pi ** 2 * df ** 3 / (3 * wf * wf), wf))
    pick = sorted(set([t[2] for t in sorted(sc)[:3]] + [t[2] for t in sorted(sc, key=lambda t: t[1])[:3]]))
    bestd = None
    besti = None
    for wf in pick:
        w = iv.mpf(wf)
        if not (w.b < mu0_lo.a):
            continue
        P_hi = TWO * rho_hi * _cosh_pos(w) - (ONE + rho_lo * rho_lo) * _sinh(w)
        ds = _sinh(w) * P_hi * (a_ub * a_ub * R_hi * R_hi + m_hi * m_hi / (rho_lo * rho_lo * _sinh(mu0_lo - w) ** 2))
        dl = ds + (iv.pi * delta / w) ** 2
        it = delta * ds + iv.pi ** 2 * delta ** 3 / (3 * w * w)
        if bestd is None or dl.b < bestd.b:
            bestd = iv.mpf(dl.b)
        if besti is None or it.b < besti.b:
            besti = iv.mpf(it.b)
    return bestd, besti


def X_lb_fn(L, Cc, m2):
    """X = c^2 x2 = (L + C + sqrt((L - C)^2 + 4 m^2 C))/2, increasing in L, C and m^2."""
    return (L + Cc + iv.sqrt((L - Cc) ** 2 + 4 * m2 * Cc)) / TWO


def T_exact(rho_lo, rho_hi, R_lo, R_hi, t_lo, t_hi, dlam_max, npieces=8, clamp_m=True):
    """Exact-root bound on T = sup dI/dL = K(k^2)/(pi sqrt X) over the slab (blueprint Sec. 4 (6)),
    k^2 = C (L - m^2)/X^2, 1 - k^2 >= 2 m sqrt C/(max(L, C) + m sqrt C) (increasing in m, so the
    slab floor m_lo = t_lo b R may be used).  Returns None if k^2 < 1 cannot be certified.
    clamp_m=False drops the integer floor m >= 1, so every quantity is homogeneous in R
    (L, C, m^2, X scale as R^2): a bound T0 at R0 gives T(R) <= T0 R0/R for R >= R0 whenever
    dlam(R)/R^2 <= dlam(R0)/R0^2 (used by the HF-2 tail)."""
    e2_lo = ONE - rho_hi * rho_hi
    e2_hi = ONE - rho_lo * rho_lo
    a_lb = pw(rho_hi, iv.mpf(-2) / 3)
    a_ub = pw(rho_lo, iv.mpf(-2) / 3)
    b_lb = pw(rho_lo, ONE / 3)
    C_lo = e2_lo * a_lb * a_lb * R_lo * R_lo
    C_hi = e2_hi * a_ub * a_ub * R_hi * R_hi
    m_lo_r = t_lo * b_lb * R_lo
    if clamp_m and m_lo_r.a < 1:
        m_lo_r = ONE  # only integers m >= 1 occur (m = 0 is the separate m0 term)
    if m_lo_r.a < 0:
        m_lo_r = iv.mpf(0)
    m2_lo = m_lo_r ** 2
    Lmax_lo = a_lb * a_lb * R_lo * R_lo * (ONE - e2_hi * t_hi * t_hi)
    Lmax_hi = a_ub * a_ub * R_hi * R_hi * (ONE - e2_lo * t_lo * t_lo)
    Lbot = max((Lmax_lo - dlam_max).a, m2_lo.a, 0)
    Ltop = Lmax_hi.b
    if Lbot >= Ltop:
        Lbot = Ltop
    Tmax = None
    for i in range(npieces):
        Lp_lo = iv.mpf(Lbot) + (iv.mpf(Ltop) - iv.mpf(Lbot)) * iv.mpf(i) / npieces
        Lp_hi = iv.mpf(Lbot) + (iv.mpf(Ltop) - iv.mpf(Lbot)) * iv.mpf(i + 1) / npieces
        Xl = X_lb_fn(iv.mpf(Lp_lo.a), C_lo, m2_lo)
        if not (Xl.a > 0):
            return None
        k2 = C_hi * (iv.mpf(Lp_hi.b) - m2_lo) / (Xl * Xl)
        if m2_lo.a > 0:
            Mx = iv.mpf(max(iv.mpf(Lp_hi.b).b, C_hi.b))
            q = iv.sqrt(m2_lo) * iv.sqrt(C_lo)
            k2b = ONE - TWO * q / (Mx + q)
            if k2b.b < k2.b:
                k2 = iv.mpf([min(k2.a, k2b.a), k2b.b])
        if k2.a < 0:
            k2 = iv.mpf([0, k2.b])
        if not (k2.b < 1):
            return None
        T = iv_agm_K(iv.mpf([0, k2.b])) / (iv.pi * iv.sqrt(iv.mpf(Xl.a)))
        if Tmax is None or T.b > Tmax.b:
            Tmax = iv.mpf(T.b)
    return Tmax


def slab0_logsum(rho_lo, rho_hi, R0, dt, dlam_max):
    """Rows m >= 1 of the first slab t in [0, dt] (blueprint Sec. 4 (6)).  With q = m sqrt C,
    1 - k^2 >= 2q/(Mx + q) and K(k) <= pi/2 + ln(1/k') (Anderson, Vamanamurthy, Vuorinen),
      sum_{1<=m<=M} T(m) <= (M pi/2 + G/2)/(pi sqrt X_lb),  G = int_0^M ln(A/u + 1/2) du
                          = 2A ln(1 + M/(2A)) + M ln(A/M + 1/2),  A = Mx/(2 sqrt C_lo),
    with M = dt b_ub R0 (G increases in M; ln(A/u + 1/2) >= 0 on [0, M] is checked) and
    X_lb = X(L_bot, C_lo, 0).  Every ratio is homogeneous of degree 0 in R and the bracket of
    degree 1, so the value at R scales as R/R0 times the value at R0 (dlam/R^2 non-increasing).
    Returns an upper bound on sum_m T(m) at R0, or None."""
    e2_lo = ONE - rho_hi * rho_hi
    e2_hi = ONE - rho_lo * rho_lo
    a_lb = pw(rho_hi, iv.mpf(-2) / 3)
    a_ub = pw(rho_lo, iv.mpf(-2) / 3)
    b_ub = pw(rho_hi, ONE / 3)
    C_lo = e2_lo * a_lb * a_lb * R0 * R0
    C_hi = e2_hi * a_ub * a_ub * R0 * R0
    if not (C_lo.a > 0):
        return None
    Lmax_lo = a_lb * a_lb * R0 * R0 * (ONE - e2_hi * dt * dt)
    Lmax_hi = a_ub * a_ub * R0 * R0
    Lbot = max((Lmax_lo - dlam_max).a, 0)
    if not (Lbot > 0):
        return None
    Xl = X_lb_fn(iv.mpf(Lbot), C_lo, iv.mpf(0))
    Mx = iv.mpf(max(Lmax_hi.b, C_hi.b))
    A = Mx / (TWO * iv.sqrt(C_lo))
    A = iv.mpf(A.a)
    M = iv.mpf((dt * b_ub * R0).b)
    if not (M.b <= (TWO * A).a):
        return None
    G = TWO * A * iv.log(ONE + M / (TWO * A)) + M * iv.log(A / M + ONE / TWO)
    S = (M * iv.pi / TWO + G / TWO) / (iv.pi * iv.sqrt(iv.mpf(Xl.a)))
    return iv.mpf(S.b)


def bot_tail_R0(rho_lo, rho_hi, R0, delta_iv, N):
    """HF-2 bottom strip uniformly in R >= R0 (blueprint Sec. 4 (5) to (7)).  Returns V with
    sum_{m>=1} int_0^delta (I_max - h_tilde_m) dy <= V (R/R0)^2 for every R >= R0, so the bottom
    error over R^2 is at most 2 V / R0^2 on the whole tail.
    Slab j >= 1: the window condition is homogeneous (LHS ~ R^{4/3}, RHS ~ R^2), so a window
    certified at R0 holds for R >= R0 with base(R) = base0 s^{4/3}, s = R/R0; otherwise the
    unconditional companion gives integ, dlam <= (value at R0) s^2.  T(R) <= T0/s (T_exact,
    clamp_m=False), so B_j(R) <= B_j0 s^{q_j}, q_j in {1/3, 1}.  Slab 0 uses slab0_logsum
    (or T_exact if it certifies), scaling like s^{q_0 + 1} with q_0 + 1 <= 2.
    Abel with B_0 := 0 (slab 0 is summed directly): every term is <= (value at R0) s."""
    b_ub = pw(rho_hi, ONE / 3)
    c_y, c_d = bot_constants(delta_iv)
    dt = ONE / N
    B = [iv.mpf(0)]
    Q = [ONE / 3]
    s0 = None
    for j in range(N):
        t_lo = iv.mpf(j) * dt
        t_hi = iv.mpf(j + 1) * dt
        base, _w = window_base(rho_lo, rho_hi, R0, R0, t_lo, t_hi, c_d)
        if base is not None:
            dlam, integ, q = iv.mpf((c_d * base).b), iv.mpf((c_y * base).b), ONE / 3
        else:
            dlam, integ = alt_bound(rho_lo, rho_hi, R0, R0, t_lo, t_hi, delta_iv)
            q = ONE
        T = T_exact(rho_lo, rho_hi, R0, R0, t_lo, t_hi, dlam, 8, clamp_m=False)
        if j == 0:
            S = slab0_logsum(rho_lo, rho_hi, R0, dt, dlam)
            cands = []
            if S is not None:
                cands.append(integ * S)
            if T is not None:
                cands.append(integ * T * (dt * b_ub * R0))
            require(len(cands) > 0, f"[HF-2] slab 0 fails on [{rho_lo}, {rho_hi}]")
            s0 = iv.mpf(min(c.b for c in cands))
            continue
        require(T is not None, f"[HF-2] T bound fails at slab {j} on [{rho_lo}, {rho_hi}]")
        B.append(iv.mpf((integ * T).b))
        Q.append(q)
    int_part = b_ub * R0 * dt * sum(B[1:], iv.mpf(0))
    tv = iv.mpf(0)
    for k in range(1, N):
        if Q[k] == Q[k - 1] or (Q[k] < Q[k - 1]):
            d = B[k] - B[k - 1]
            if d.b > 0:
                tv += iv.mpf(d.b)
        else:
            tv += B[k]
    return iv.mpf((s0 + int_part + tv).b)


def bot_constants(delta_iv):
    c_y = (iv.mpf(3) / 5) * pw(delta_iv, iv.mpf(5) / 3) * pw(3 * iv.pi, TWO / 3)
    c_d = pw(3 * iv.pi * delta_iv, TWO / 3)
    return c_y, c_d


def iv_bot_abel_2d(rho_iv, R_iv, delta_iv, N=60, npieces=8):
    """
    Rigorous upper bound on 2 * sum_{m>=1} int_0^delta (I_max(m) - h_tilde_m(y)) dy over the rectangle
    (rho_iv, R_iv), including the Abel discrete-to-integral excess (blueprint Sec. 4 (5), (6)).
    Per slab t in [j/N, (j+1)/N]: integ_j = min(window bound c_y (G_w/2)^{2/3}, alt bound),
    dlam_j likewise, T_j = exact-root bound, B_j = integ_j * T_j.  Then
      sum_m B(m/(bR)) <= b_ub R_hi dt sum_j B_j + sum_{k>=1} (B_k - B_{k-1})_+ .
    """
    rho_lo, rho_hi = iv.mpf(rho_iv.a), iv.mpf(rho_iv.b)
    R_lo, R_hi = iv.mpf(R_iv.a), iv.mpf(R_iv.b)
    b_ub = pw(rho_hi, ONE / 3)
    c_y, c_d = bot_constants(delta_iv)
    dt = ONE / N
    B = []
    for j in range(N):
        t_lo = iv.mpf(j) * dt
        t_hi = iv.mpf(j + 1) * dt
        m_top = t_hi * b_ub * R_hi
        if m_top.b < 1:
            B.append(iv.mpf(0))  # no integer m >= 1 in this slab
            continue
        base, _w = window_base(rho_lo, rho_hi, R_lo, R_hi, t_lo, t_hi, c_d)
        dlam, integ = alt_bound(rho_lo, rho_hi, R_lo, R_hi, t_lo, t_hi, delta_iv)
        if base is not None:
            if (c_d * base).b < dlam.b:
                dlam = iv.mpf((c_d * base).b)
            if (c_y * base).b < integ.b:
                integ = iv.mpf((c_y * base).b)
        T = T_exact(rho_lo, rho_hi, R_lo, R_hi, t_lo, t_hi, iv.mpf(dlam.b), npieces)
        require(T is not None, f"T bound fails at slab {j} on {rho_iv} x {R_iv}")
        B.append(iv.mpf((integ * T).b))
    int_part = b_ub * R_hi * dt * sum(B, iv.mpf(0))
    tv = iv.mpf(0)
    for k in range(1, N):
        d = B[k] - B[k - 1]
        if d.b > 0:
            tv += iv.mpf(d.b)
    return TWO * (int_part + tv)


def eval_net_2d_rect(rho_iv, R_iv, p1, osc, osc_xchk, m_split=10, N_bot=60):
    """Certify Net(rho, R) > 0 uniformly on 2D rectangle (rho_iv, R_iv)."""
    rho_lo, rho_hi = iv.mpf(rho_iv.a), iv.mpf(rho_iv.b)
    R_lo, R_hi = iv.mpf(R_iv.a), iv.mpf(R_iv.b)
    a_ub = iv.exp((-iv.mpf(2) / iv.mpf(3)) * iv.log(rho_lo))
    b_lb = iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log(rho_lo))
    b_ub = iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log(rho_hi))
    rho_23_ub = iv.exp((iv.mpf(2) / iv.mpf(3)) * iv.log(rho_hi))
    rho_m13_ub = iv.exp((-iv.mpf(1) / iv.mpf(3)) * iv.log(rho_lo))
    area_lb = iv.mpf(iv_surface_area_prolate(rho_iv).a)

    # Confirm b*R >= m_split on entire rectangle
    require((b_lb * R_lo).a >= m_split, f"b*R < m_split on {rho_iv} x {R_iv}")

    er_b = get_eps_r_nu(iv.mpf(m_split), p1, osc)
    ea_b = get_eps_a_m(m_split, p1, osc, osc_xchk)
    delta_b = iv.mpf("0.25") - er_b

    kappa_lb = (iv.mpf("0.25") - er_b) * area_lb - (iv.mpf("0.5") + ea_b) * iv.mpf("0.25") * rho_23_ub
    require(kappa_lb.a > 0)
    gain_lb = kappa_lb * R_lo * R_lo

    # m = 0: min(Ball_m0, exact CylStack_m0)
    err_m0_ball = ((iv.mpf(1) / rho_lo) - iv.mpf(1)) * (rho_m13_ub * R_hi * R_hi / iv.mpf(8))
    M0 = max(1, int(round(math.sqrt(float(rho_m13_ub.b) * float(R_hi.b) / (2.0 * math.pi * float(b_ub.b))))))
    err_m0_cyl = (
        (rho_m13_ub * R_hi * R_hi) / (iv.mpf(4) * iv.pi * iv.mpf(M0))
        + iv.mpf(M0) * (b_ub * R_hi / iv.mpf(2) + iv.mpf("0.5"))
        + b_ub * R_hi / iv.pi
        + a_ub * R_hi / (iv.mpf(2) * iv.pi)
    )
    err_m0 = iv.mpf(min(err_m0_ball.b, err_m0_cyl.b))

    # m-sum: m = 0 seam A(0) - int_{-1/2}^{1/2} A <= aR/(4*pi) (|A'(m)| <= aR/pi, blueprint Sec. 4 (2))
    # + I_max(0) discretization (2*delta_b*aR)
    err_msum = (iv.mpf(1) / (iv.mpf(4) * iv.pi) + iv.mpf(2) * delta_b) * a_ub * R_hi

    # small-m extra error (m = 1 .. m_split - 1), including exact extra on (1/2 + ea(m))*(1/4 + er(m))!
    top_base = (iv.mpf("0.5") + ea_b) * (iv.mpf("0.25") + er_b)
    err_sm = iv.mpf(0)
    for m in range(1, m_split):
        er_m = get_eps_r_nu(iv.mpf(m), p1, osc)
        ea_m = get_eps_a_m(m, p1, osc, osc_xchk)
        der = max(iv.mpf(0).a, (er_m - er_b).b)
        dea = max(iv.mpf(0).a, (ea_m - ea_b).b)
        dtop = max(iv.mpf(0).a, ((iv.mpf("0.5") + ea_m) * (iv.mpf("0.25") + er_m) - top_base).b)
        err_sm += iv.mpf(2) * iv.mpf(der) * a_ub * R_hi + iv.mpf(2) * iv.mpf(dea) * (b_ub * R_hi / iv.pi) + iv.mpf(2) * iv.mpf(dtop)

    # Exact K_m <= F_m(0) + 1/4 + er_b overhead (ZERO k=0 exception since Theorem B now holds for ALL k >= 0!)
    err_top = iv.mpf(2) * top_base * b_ub * R_hi

    # Abel TV term: proved C99 strip bound b_ub I_ub / (4 rho_lo) times R (blueprint Sec. 4 (5))
    err_tv = iv_tv_coeff(rho_iv) * R_hi

    # Sharp bottom-strip bound WITH exact Abel summation TV excess
    err_bot = iv_bot_abel_2d(rho_iv, R_iv, delta_b, N=N_bot)

    net_lb = gain_lb - (err_m0 + err_msum + err_sm + err_top + err_tv + err_bot)
    return net_lb


def certify_hf2_tail(rho_iv, R_tail, p1, osc, osc_xchk, m_split=10, N_bot=60):
    """
    Certify [HF-2]: Net(rho, R) / R^2 > 0 for ALL R >= R_tail on the strip rho in rho_iv.
    Every term of Err(R) / R^2 is bounded by its value at R0 = R_tail, uniformly in R >= R0:
      - err_m0 / R^2: proved cylinder stack (Sec. 4) with M0 fixed at R0: const + C1/R + C0/R^2;
      - err_msum, err_sm, err_top / R^2: O(1/R) + O(1/R^2);
      - err_tv / R^2: Abel TV term C_TV / R, C_TV from the C99 TV certificate (blueprint Sec. 4 (5));
      - err_bot / R^2: bot_tail_R0 (window base or companion bound, exact-root T, Abel sum),
        each slab scaling as s^q with q <= 2, s = R/R0.
    """
    rho_lo, rho_hi = iv.mpf(rho_iv.a), iv.mpf(rho_iv.b)
    R0 = iv.mpf(R_tail)
    e2_hi = iv.mpf(1) - rho_lo * rho_lo
    a_lb = iv.exp((-iv.mpf(2) / iv.mpf(3)) * iv.log(rho_hi))
    a_ub = iv.exp((-iv.mpf(2) / iv.mpf(3)) * iv.log(rho_lo))
    b_lb = iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log(rho_lo))
    b_ub = iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log(rho_hi))
    rho_23_ub = iv.exp((iv.mpf(2) / iv.mpf(3)) * iv.log(rho_hi))
    rho_m13_ub = iv.exp((-iv.mpf(1) / iv.mpf(3)) * iv.log(rho_lo))
    area_lb = iv.mpf(iv_surface_area_prolate(rho_iv).a)

    require((b_lb * R0).a >= m_split)
    er_b = get_eps_r_nu(iv.mpf(m_split), p1, osc)
    ea_b = get_eps_a_m(m_split, p1, osc, osc_xchk)
    delta_b = iv.mpf("0.25") - er_b

    kappa_lb = (iv.mpf("0.25") - er_b) * area_lb - (iv.mpf("0.5") + ea_b) * iv.mpf("0.25") * rho_23_ub

    # m = 0 divided by R^2 (evaluated at R = R0 with FIXED M0; strictly decreasing for R >= R0!)
    m0_ball_r2 = ((iv.mpf(1) / rho_lo) - iv.mpf(1)) * (rho_m13_ub / iv.mpf(8))
    M0 = max(1, int(round(math.sqrt(float(rho_m13_ub.b) * float(R0.a) / (2.0 * math.pi * float(b_ub.b))))))
    m0_cyl_r2 = (
        rho_m13_ub / (iv.mpf(4) * iv.pi * iv.mpf(M0))
        + (iv.mpf(M0) * b_ub / iv.mpf(2) + b_ub / iv.pi + a_ub / (iv.mpf(2) * iv.pi)) / R0
        + iv.mpf(M0) / (iv.mpf(2) * R0 * R0)
    )
    m0_r2 = iv.mpf(min(m0_ball_r2.b, m0_cyl_r2.b))

    msum_r2 = (iv.mpf(1) / (iv.mpf(4) * iv.pi) + iv.mpf(2) * delta_b) * a_ub / R0
    top_base = (iv.mpf("0.5") + ea_b) * (iv.mpf("0.25") + er_b)
    sm_r2 = iv.mpf(0)
    for m in range(1, m_split):
        er_m = get_eps_r_nu(iv.mpf(m), p1, osc)
        ea_m = get_eps_a_m(m, p1, osc, osc_xchk)
        der = max(iv.mpf(0).a, (er_m - er_b).b)
        dea = max(iv.mpf(0).a, (ea_m - ea_b).b)
        dtop = max(iv.mpf(0).a, ((iv.mpf("0.5") + ea_m) * (iv.mpf("0.25") + er_m) - top_base).b)
        sm_r2 += (iv.mpf(2) * iv.mpf(der) * a_ub + iv.mpf(2) * iv.mpf(dea) * b_ub / iv.pi) / R0 + iv.mpf(2) * iv.mpf(dtop) / (R0 * R0)
    top_r2 = iv.mpf(2) * top_base * b_ub / R0
    tv_r2 = iv_tv_coeff(rho_iv) / R0

    # Bottom strip divided by R^2: every slab bound at R is (value at R0) times s^q, s = R/R0,
    # with total exponent <= 2 (blueprint Sec. 4 (5) to (7)), so bot/R^2 <= 2 V/R0^2 on R >= R0.
    bot_r2 = TWO * bot_tail_R0(rho_lo, rho_hi, R0, delta_b, N_bot) / (R0 * R0)

    net_r2_lb = kappa_lb - (m0_r2 + msum_r2 + sm_r2 + top_r2 + tv_r2 + bot_r2)
    require(net_r2_lb.a > 0, f"[HF-2] failed on {rho_iv} at R0={R_tail}: {net_r2_lb}")
    return float(net_r2_lb.a), M0


def _hf3_S(z):
    """Enclosure of S(z) = sinh(z)/z on z in [z.a, z.b] subset [0, inf); S is increasing, S(0) = 1."""
    def at(v):
        v = iv.mpf(v)
        if v.b == 0:
            return iv.mpf(1)
        if v.b < iv.mpf("1e-6").a:
            # 1 <= S(v) <= 1 + v^2/6 * cosh(v) <= 1 + v^2 / 5 for v <= 1e-6
            return iv.mpf([1, (ONE + v * v / 5).b])
        return _sinh(v) / v
    lo = at(z.a)
    hi = at(z.b)
    return iv.mpf([lo.a, hi.b])


def _hf3_alpha(rho_lo, rho_hi):
    """alpha(rho) = atanh(rho)/rho, increasing on [0, 1), alpha(0) = 1."""
    def at(r):
        r = iv.mpf(r)
        if r.b == 0:
            return iv.mpf(1)
        return iv.log((ONE + r) / (ONE - r)) / (TWO * r)
    lo = at(rho_lo.a) if rho_lo.a > 0 else iv.mpf(1)
    hi = at(rho_hi.b)
    return iv.mpf(max(lo.a, 1)), iv.mpf(hi.b)


def _hf3_omega_grid():
    return [iv.mpf(k) / 200 for k in range(2, 199)]


def hf3_scaled_window(rho_lo, rho_hi, t_lo, t_hi, c_d, x0):
    """Best fac_hi over omega with c_d x0^{-1/3} fac_hi < A_lo (window test), or None."""
    al_lo, al_hi = _hf3_alpha(rho_lo, rho_hi)
    xm = pw(x0, -ONE / 3)
    best = None
    for w in _hf3_omega_grid():
        if not (w.b < al_lo.a):
            continue
        zl, zh = rho_lo * w, rho_hi * w
        zpl, zph = rho_lo * (al_lo - w), rho_hi * (al_hi - w)
        Sz = _hf3_S(iv.mpf([zl.a, zh.b]))
        Szp = _hf3_S(iv.mpf([zpl.a, zph.b]))
        Ch_zl = _cosh_pos(iv.mpf(zl.a))
        Ch_zph = _cosh_pos(iv.mpf(zph.b))
        g_hi = Ch_zph / ((al_lo - w) ** 3 * iv.mpf(Szp.a) ** 3)
        fac = pw(rho_hi ** 2 + t_hi ** 2 * g_hi, TWO / 3)
        br = TWO * Ch_zl - (ONE + rho_hi ** 2) * w * iv.mpf(Sz.b)
        if not (br.a > 0):
            continue
        A_lo = w * iv.mpf(Sz.a) * br * (rho_lo ** 2 + t_lo ** 2 / ((al_hi - w) * iv.mpf(Szp.b)) ** 2)
        if (c_d * xm * fac).b < A_lo.a:
            if best is None or fac.b < best.b:
                best = iv.mpf(fac.b)
    return best


def hf3_scaled_alt(rho_lo, rho_hi, t_lo, t_hi, delta, x0):
    """min over omega of (dl_sc, integ_sc) upper bounds:
    Delta_sc <= A_hi + pi^2 y^2/(omega^2 x)."""
    al_lo, al_hi = _hf3_alpha(rho_lo, rho_hi)
    bd = bi = None
    for w in _hf3_omega_grid():
        if not (w.b < al_lo.a):
            continue
        zl, zh = rho_lo * w, rho_hi * w
        zpl, zph = rho_lo * (al_lo - w), rho_hi * (al_hi - w)
        Sz = _hf3_S(iv.mpf([zl.a, zh.b]))
        Szp = _hf3_S(iv.mpf([zpl.a, zph.b]))
        Ch_zh = _cosh_pos(iv.mpf(zh.b))
        br = TWO * Ch_zh - (ONE + rho_lo ** 2) * w * iv.mpf(Sz.a)
        if not (br.a > 0):
            continue
        A_hi = w * iv.mpf(Sz.b) * br * (rho_hi ** 2 + t_hi ** 2 / ((al_lo - w) * iv.mpf(Szp.a)) ** 2)
        dl = A_hi + iv.pi ** 2 * delta ** 2 / (w * w * x0)
        it = delta * A_hi + iv.pi ** 2 * delta ** 3 / (3 * w * w * x0)
        if bd is None or dl.b < bd.b:
            bd = iv.mpf(dl.b)
        if bi is None or it.b < bi.b:
            bi = iv.mpf(it.b)
    return bd, bi


def hf3_T_sc_exact(rho_lo, rho_hi, t_lo, t_hi, dl, npieces=8):
    """Upper bound on T_sc = a R T = K(k^2)/(pi sqrt(X_sc)) over rho, t in the box and
    d = (1 - e^2 t^2) - l in [0, min(dl, 1 - t_lo^2)]."""
    e2_lo = ONE - rho_hi ** 2
    e2_hi = ONE - rho_lo ** 2
    s_lo = t_lo ** 2 + rho_lo ** 2 * (ONE - t_hi ** 2)
    beta_lo = rho_lo ** 2 * (ONE + t_lo ** 2) - t_hi ** 2
    beta_hi = rho_hi ** 2 * (ONE + t_hi ** 2) - t_lo ** 2
    q4 = 4 * t_lo ** 2 * rho_lo ** 2 * e2_lo
    dtop = iv.mpf(min(dl.b, (ONE - t_lo ** 2).b))
    if dtop.b < 0:
        dtop = iv.mpf(0)
    tre = t_lo * rho_lo * iv.sqrt(e2_lo)
    alt_num = TWO * tre / (ONE + tre)
    Tmax = None
    for i in range(npieces):
        d_lo = iv.mpf((dtop * i / npieces).a)
        d_hi = iv.mpf((dtop * (i + 1) / npieces).b)
        if d_hi.b < beta_lo.a:
            dist = beta_lo - d_hi
        elif d_lo.a > beta_hi.b:
            dist = d_lo - beta_hi
        else:
            dist = iv.mpf(0)
        if dist.a < 0:
            dist = iv.mpf(0)
        Dmin = iv.mpf((dist ** 2 + q4).a)
        sD = iv.sqrt(Dmin)
        eta_hi = iv.mpf(min((rho_hi ** 2).b, (TWO * rho_hi ** 2 * d_hi / (s_lo + d_hi + sD)).b))
        n1 = s_lo + e2_lo * d_lo - eta_hi * (TWO - eta_hi)
        n2 = sD - rho_hi ** 2 * d_hi
        num_lo = max(n1.a, n2.a, alt_num.a)
        require(num_lo > 0, f"T_sc: num_lo <= 0 at t=[{t_lo},{t_hi}] rho=[{rho_lo},{rho_hi}]")
        k2 = ONE - iv.mpf(num_lo)
        require(k2.b < 1)
        T = iv_agm_K(iv.mpf([0, max(k2.b, 0)])) / (iv.pi * iv.sqrt(ONE - eta_hi))
        if Tmax is None or T.b > Tmax.b:
            Tmax = iv.mpf(T.b)
    return Tmax


def _hf3_rho_boxes(rho_max, K):
    out = []
    for k in range(K + 1):
        out.append((rho_max / 2 ** (k + 1), rho_max / 2 ** k))
    out.append((iv.mpf(0), rho_max / 2 ** (K + 1)))
    return [(iv.mpf(a.a) if a != 0 else iv.mpf(0), iv.mpf(b.b)) for a, b in out]


def hf3_bottom(rho_max, x0, delta_b, N_bot, K_rho=6, npieces=8, verbose=False):
    c_y, c_d = bot_constants(delta_b)
    xm = pw(x0, -ONE / 3)
    dt = ONE / N_bot
    boxes = _hf3_rho_boxes(rho_max, K_rho)
    chat = []
    for j in range(1, N_bot):
        t_lo = iv.mpf(j) * dt
        t_hi = iv.mpf(j + 1) * dt
        cj = None
        for (rl, rh) in boxes:
            fac = hf3_scaled_window(rl, rh, t_lo, t_hi, c_d, x0)
            dla, ita = hf3_scaled_alt(rl, rh, t_lo, t_hi, delta_b, x0)
            dl, integ = dla, ita
            if fac is not None:
                dw = c_d * xm * fac
                iw = c_y * xm * fac
                if dl is None or dw.b < dl.b:
                    dl = iv.mpf(dw.b)
                if integ is None or iw.b < integ.b:
                    integ = iv.mpf(iw.b)
            require(dl is not None and integ is not None, f"no bound slab {j}")
            T = hf3_T_sc_exact(rl, rh, t_lo, t_hi, dl, npieces)
            c = iv.mpf((integ * T).b)
            if cj is None or c.b > cj.b:
                cj = c
        chat.append(cj)
        if verbose and j % 10 == 0:
            print(f"  slab {j}: chat={float(cj.b):.5f}", flush=True)
    slab0 = TWO * dt * delta_b
    intp = TWO * dt * sum(chat, iv.mpf(0))
    ab = chat[0]
    for k in range(1, len(chat)):
        d = chat[k] - chat[k - 1]
        if d.b > 0:
            ab += iv.mpf(d.b)
    abp = TWO * ab / iv.sqrt(x0)
    return iv.mpf((slab0 + intp + abp).b), slab0, intp, abp, chat



def certify_hf3_thin_needle_tail(rho_max_frac, x_start, p1, osc, osc_xchk, m_split=10, N_bot=80):
    """
    Certify [HF-3]: UNIFORMLY for ALL rho in (0, rho_max] and ALL x = lam * rho^{2/3} >= x_start:
      (rho * Net(rho, R)) / x > 0.
    Note on x >= x0:
      Every scaled slab majorant c_j is evaluated at x0 and is non-increasing in x, so the
      fixed numbers c_j(x0) bound all x >= x0.  The integral part of the bottom strip is then a
      constant and the Abel part goes like x^{-1/2}; every other loss term is non-increasing in x.
      M0 is fixed to the integer chosen at (x0, rho_max) for all x >= x0.
      The Abel TV term is rho err_tv / x <= I_ub / (4 sqrt(x0)), I_ub from the C99 TV certificate on [0, rho_max].
    """
    rho_max = frac_to_iv(rho_max_frac)
    x0 = iv.mpf(x_start)
    sx0 = iv.sqrt(x0)
    require(sx0.a >= m_split, f"sqrt(x_start) < m_split")

    er_b = get_eps_r_nu(iv.mpf(m_split), p1, osc)
    ea_b = get_eps_a_m(m_split, p1, osc, osc_xchk)
    delta_b = iv.mpf("0.25") - er_b

    # Gain * rho / x
    e_min = iv.sqrt(iv.mpf(1) - rho_max * rho_max)
    require(rho_max.a > 0 and e_min.a > 0)
    asin_over_e_lb = iv_atan(e_min / rho_max) / e_min
    kappa_sc_lb = (iv.mpf("0.25") - er_b) * (iv.mpf("0.5") * asin_over_e_lb) - (iv.mpf("0.5") + ea_b) * iv.mpf("0.25") * rho_max
    require(kappa_sc_lb.a > 0)

    # m = 0 CylStack * rho / x (choose fixed M0 optimal at x0, rho_max)
    M0 = max(1, int(round(math.sqrt(float(x0.a) / (2.0 * math.pi * float(rho_max.b) * (float(sx0.a) + 1.0))))))
    m0_sc = (
        iv.mpf(1) / (iv.mpf(4) * iv.pi * iv.mpf(M0))
        + rho_max * iv.mpf(M0) * (iv.mpf("0.5") / sx0 + iv.mpf("0.5") / x0)
        + rho_max / (iv.pi * sx0)
        + iv.mpf(1) / (iv.mpf(2) * iv.pi * sx0)
    )

    # msum, sm, top, tv * rho / x
    msum_sc = (iv.mpf(1) / (iv.mpf(4) * iv.pi) + iv.mpf(2) * delta_b) / sx0
    top_base = (iv.mpf("0.5") + ea_b) * (iv.mpf("0.25") + er_b)
    sm_sc = iv.mpf(0)
    for m in range(1, m_split):
        er_m = get_eps_r_nu(iv.mpf(m), p1, osc)
        ea_m = get_eps_a_m(m, p1, osc, osc_xchk)
        der = max(iv.mpf(0).a, (er_m - er_b).b)
        dea = max(iv.mpf(0).a, (ea_m - ea_b).b)
        dtop = max(iv.mpf(0).a, ((iv.mpf("0.5") + ea_m) * (iv.mpf("0.25") + er_m) - top_base).b)
        sm_sc += (iv.mpf(2) * iv.mpf(der) + iv.mpf(2) * iv.mpf(dea) * rho_max / iv.pi) / sx0 + iv.mpf(2) * iv.mpf(dtop) * rho_max / x0
    top_sc = iv.mpf(2) * top_base * rho_max / sx0
    h3_lo, h3_hi, I3_ub = load_tv_cert()["hf3"]
    require(h3_lo == 0 and h3_hi == rho_max_frac, "TV certificate HF3 strip must be [0, rho_max]")
    tv_sc = I3_ub / (iv.mpf(4) * sx0)

    # Bottom strip * rho / x, uniform in rho in (0, rho_max] (blueprint Sec. 4 (5), (6)):
    # scaled window base, exact root bound T_sc = aR T, slab 0 bound B_m rho <= delta_b sqrt(x),
    # and the Abel step.  All slab majorants are taken at x0 and are non-increasing in x.
    bot_sc, bot_j0_sc, int_part_sc, abel_part_sc, _chat = hf3_bottom(rho_max, x0, delta_b, N_bot)

    net_sc_lb = kappa_sc_lb - (m0_sc + msum_sc + sm_sc + top_sc + tv_sc + bot_sc)
    require(net_sc_lb.a > 0, f"[HF-3] failed at x0={x_start}: {net_sc_lb}")
    return {
        "status": "CERTIFIED",
        "rho_interval": f"(0, {rho_max_frac}]",
        "x_interval": f"[{x_start}, +inf)",
        "M0_fixed": M0,
        "kappa_scaled_lb": float(kappa_sc_lb.a),
        "m0_scaled_ub": float(m0_sc.b),
        "msum_scaled_ub": float(msum_sc.b),
        "sm_scaled_ub": float(sm_sc.b),
        "top_scaled_ub": float(top_sc.b),
        "tv_scaled_ub": float(tv_sc.b),
        "bot_scaled_ub": float(bot_sc.b),
        "bot_j0_scaled_ub": float(bot_j0_sc.b),
        "bot_abel_tv_scaled_ub": float(abel_part_sc.b),
        "min_rho_net_over_x_lb": float(net_sc_lb.a),
        "monotone_in_x_for_all_x_ge_x0": True,
    }


_STRIP_CTX = {}


def _hf1_hf2_strip(i):
    """[HF-1] and [HF-2] on the rho strip [edges[i], edges[i + 1]] (run in a worker process)."""
    edges, R_TAIL_INT, LAM_TAIL = _STRIP_CTX["edges"], _STRIP_CTX["R_tail"], _STRIP_CTX["lam_tail"]
    p1, osc, osc_xchk = _STRIP_CTX["p1"], _STRIP_CTX["osc"], _STRIP_CTX["osc_xchk"]
    r_lo_f, r_hi_f = edges[i], edges[i + 1]
    rho_iv = iv.mpf([frac_to_iv(r_lo_f).a, frac_to_iv(r_hi_f).b])
    b_lb_strip = iv.exp((iv.mpf(1) / iv.mpf(3)) * iv.log(iv.mpf(rho_iv.a)))

    def choose_ms(R_val):
        return max(10, min(38, int(float((b_lb_strip * iv.mpf(R_val)).a))))

    # Find smallest integer R_start where [R_start, R_start+2] is certified!
    lo, hi = 35, 160
    while lo < hi:
        mid = (lo + hi) // 2
        R_test = iv.mpf([mid, mid + 2])
        if (b_lb_strip * iv.mpf(mid)).a >= 10:
            ms = choose_ms(mid)
            if eval_net_2d_rect(rho_iv, R_test, p1, osc, osc_xchk, m_split=ms, N_bot=60).a > 0:
                hi = mid
                continue
        lo = mid + 1
    R_start = lo
    lam_start = R_start * R_start

    # Cover [R_start, R_TAIL_INT] with contiguous R-intervals (adaptive width!)
    cur_R = R_start
    min_net_strip = 1e30
    n_rects = 0
    while cur_R < R_TAIL_INT:
        step = max(2, min(R_TAIL_INT - cur_R, int(cur_R * 0.12)))
        ms = choose_ms(cur_R)
        while step >= 1:
            R_rect = iv.mpf([cur_R, cur_R + step])
            nlb = eval_net_2d_rect(rho_iv, R_rect, p1, osc, osc_xchk, m_split=ms, N_bot=60)
            if nlb.a > 0:
                if float(nlb.a) < min_net_strip:
                    min_net_strip = float(nlb.a)
                cur_R += step
                n_rects += 1
                break
            step = step // 2
        else:
            raise RuntimeError(f"Failed [HF-1] at rho=[{r_lo_f}, {r_hi_f}], R={cur_R}")

    hf1 = ({
        "rho_lo_frac": str(r_lo_f),
        "rho_hi_frac": str(r_hi_f),
        "rho_lo": float(r_lo_f),
        "rho_hi": float(r_hi_f),
        "R_start": R_start,
        "lam_start": lam_start,
        "R_end": R_TAIL_INT,
        "lam_end": LAM_TAIL,
        "num_R_rects": n_rects,
        "min_net_lb": min_net_strip,
    })

    # Certify [HF-2] tail R >= R_TAIL_INT on this strip!
    net_r2_lb, M0_tail = certify_hf2_tail(rho_iv, R_TAIL_INT, p1, osc, osc_xchk, m_split=choose_ms(R_TAIL_INT), N_bot=60)
    hf2 = ({
        "rho_lo_frac": str(r_lo_f),
        "rho_hi_frac": str(r_hi_f),
        "R_tail": R_TAIL_INT,
        "lam_tail": LAM_TAIL,
        "M0_fixed": M0_tail,
        "min_net_over_R2_lb": net_r2_lb,
        "monotone_in_R": True,
    })
    line = (f"  rho=[{float(r_lo_f):.3f}, {float(r_hi_f):.3f}] | [HF-1]: R_start={R_start:3d} (lam={lam_start:5d}), {n_rects:2d} rects, min_net=+{min_net_strip:7.2f} | [HF-2]: Net/R^2 >= +{net_r2_lb:.5f}")
    return hf1, hf2, line


def main():
    p1 = json.loads((RESULTS_DIR / "polya_3d_prolate_lemmas12_iv_cert.json").read_text())
    p2 = json.loads((RESULTS_DIR / "polya_3d_prolate_endpoints_iv_cert.json").read_text())
    osc = json.loads((RESULTS_DIR / "polya_3d_prolate_osc_iv_cert.json").read_text())
    osc_xchk = json.loads((RESULTS_DIR / "polya_3d_prolate_osc_crosscheck_iv.json").read_text())

    print("=== 1. CERTIFYING 3D BALL m = 0 BOUND N_{m=0}(X^2; B_1) <= X^2 / 8 FOR ALL X >= 0 ===")
    ball_m0 = certify_ball_m0(p1, p2, osc)
    print(f"  CERTIFIED! X_split={ball_m0['X_split']}, eigs<={ball_m0['X_split']}: {ball_m0['ball_m0_eigs_le_X_split']}, min_gap={ball_m0['min_gap_X_in_0_X_split']:.4f}, excess({ball_m0['X_split']})={ball_m0['excess_at_X_split_ub']:.4f}, deriv={ball_m0['deriv_at_X_split_ub']:.4f}")

    print("\n=== 2. CERTIFYING [HF-3]: THIN-NEEDLE INFINITE TAIL rho in (0, 0.020], x >= 500 ===")
    hf3 = certify_hf3_thin_needle_tail(Fraction(1, 50), 500, p1, osc, osc_xchk, m_split=16, N_bot=80)
    print(f"  CERTIFIED! kappa_sc={hf3['kappa_scaled_lb']:.5f}, bot={hf3['bot_scaled_ub']:.5f} (abel_tv={hf3['bot_abel_tv_scaled_ub']:.5f}), min (rho*Net/x) = +{hf3['min_rho_net_over_x_lb']:.5f}")

    print("\n=== 3. CERTIFYING [HF-1] (rho in [0.020, 1.000] x [lam_low, 320^2 = 102400]) & [HF-2] (lam >= 320^2 = 102400) ===")
    # Partition [1/50, 1] into fine exact-Fraction strips so interval overestimation is tiny
    edges = [
        Fraction(1, 50), Fraction(1, 40), Fraction(3, 100), Fraction(1, 25),
        Fraction(1, 20), Fraction(3, 50), Fraction(2, 25), Fraction(1, 10),
        Fraction(3, 25), Fraction(3, 20), Fraction(1, 5), Fraction(1, 4),
        Fraction(3, 10), Fraction(7, 20), Fraction(2, 5), Fraction(9, 20),
        Fraction(1, 2), Fraction(11, 20), Fraction(3, 5), Fraction(13, 20),
        Fraction(7, 10), Fraction(3, 4), Fraction(4, 5), Fraction(17, 20),
        Fraction(9, 10), Fraction(47, 50), Fraction(24, 25), Fraction(49, 50),
        Fraction(197, 200), Fraction(99, 100), Fraction(1, 1),
    ]
    R_TAIL_INT = 320
    LAM_TAIL = R_TAIL_INT * R_TAIL_INT  # 102400

    hf1_strips = []
    hf2_strips = []
    total_rects = 0

    _STRIP_CTX.update(edges=edges, R_tail=R_TAIL_INT, lam_tail=LAM_TAIL, p1=p1, osc=osc, osc_xchk=osc_xchk)
    nproc = int(os.environ.get("HF_PROCS", "8"))
    with multiprocessing.get_context("fork").Pool(nproc) as pool:
        for hf1, hf2, line in pool.imap(_hf1_hf2_strip, range(len(edges) - 1)):
            hf1_strips.append(hf1)
            hf2_strips.append(hf2)
            total_rects += hf1["num_R_rects"]
            print(line, flush=True)

    # Verify seamless junction with Pillar 2 Small-e Ball Transfer (rho in [49/50, 1], lam_ceil_lb = 5790.25)!
    for st in hf1_strips:
        if Fraction(st["rho_lo_frac"]) >= Fraction(49, 50):
            require(st["lam_start"] < 5790.0, f"Ball seam gap on {st}: lam_start={st['lam_start']}")

    out = {
        "certificate": "polya_3d_prolate_hf_iv_cert",
        "iv_dps": iv.dps,
        "tv_certificate": {
            "source": "polya_3d_prolate_tv_cert.c",
            "results": "polya_3d_prolate_tv_cert.json",
            "hf3_I_ub": float(load_tv_cert()["hf3"][2].b),
            "C_TV_by_strip": {f"{a}..{b}": float(iv_tv_coeff(iv.mpf([frac_to_iv(a).a, frac_to_iv(b).b])).b) for a, b in zip(edges[:-1], edges[1:])},
        },
        "ball_m0": ball_m0,
        "hf3_thin_needle_tail": hf3,
        "hf1_bulk_continuum": {
            "status": "CERTIFIED",
            "rho_min_frac": str(edges[0]),
            "rho_max_frac": str(edges[-1]),
            "lam_tail": LAM_TAIL,
            "total_strips": len(hf1_strips),
            "total_2d_rects": total_rects,
            "max_lam_start_on_0_02_to_0_98": max(s["lam_start"] for s in hf1_strips if Fraction(s["rho_hi_frac"]) <= Fraction(49, 50)),
            "max_lam_start_on_0_98_to_1_00": max(s["lam_start"] for s in hf1_strips if Fraction(s["rho_lo_frac"]) >= Fraction(49, 50)),
            "strips": hf1_strips,
        },
        "k0_riccati_angular": {
            "status": "CERTIFIED",
            "K_ub_str": str(k0_K_ub()),
            "method": "Riccati trial function w = alpha tan + beta sin cos, Lambda_0 >= m(m+1) + beta; "
                      "I_lb(m, c) min over c on iv bins of [0, 40m] plus monotone tail c >= 40m",
            "I_lb_min_by_m_str": {str(mm): str(v) for mm, v in sorted(_K0_TARGET.items())},
            "I_lb_min_m4_str": (k0_riccati_Ilb_min(4), str(_K0_TARGET[4]))[1],
        },
        "hf2_large_R_tail": {
            "status": "CERTIFIED",
            "R_tail": R_TAIL_INT,
            "lam_tail": LAM_TAIL,
            "total_strips": len(hf2_strips),
            "min_net_over_R2_lb": min(s["min_net_over_R2_lb"] for s in hf2_strips),
            "strips": hf2_strips,
        },
    }
    out_path = RESULTS_DIR / "polya_3d_prolate_hf_iv_cert.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nALL PILLAR 3 REGIMES ([Ball-m0], [HF-1], [HF-2], [HF-3]) CERTIFIED! Saved to {out_path}")
    print(f"  Max lam_start on [0.02, 0.98]: {out['hf1_bulk_continuum']['max_lam_start_on_0_02_to_0_98']}")
    print(f"  Max lam_start on [0.98, 1.00]: {out['hf1_bulk_continuum']['max_lam_start_on_0_98_to_1_00']} (vs Ball Transfer 5790.25!)")


if __name__ == "__main__":
    main()
