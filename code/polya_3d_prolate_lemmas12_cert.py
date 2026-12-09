#!/usr/bin/env python3
"""
Pillar 1: Zero-Black-Box Outward-Rounded mpmath.iv Certifier for 3D Prolate Spheroids
  - Theorem A (Prolate Radial Quantization, ALL c > 0, m >= 1, Lam_tilde >= m^2, mu_0 > 0)
  - Theorem B (Prolate Angular Quantization, ALL c > 0, m >= 1, k = l - m >= 1)

ZERO black-box special functions: Ai(0), Ai'(0), Bi(0), Bi'(0) are computed via exact
convergent Maclaurin / Gamma series in mpmath.iv (iv.dps = 50).
Rigorous Riccati lower bounds are proved via explicit piecewise-linear subsolutions
checked in outward-rounded mpmath.iv (comparison theorem for rho' = P(u) - rho^2).
"""
import json
import math
from pathlib import Path
from fractions import Fraction
import mpmath as mp
from mpmath import iv

iv.dps = 50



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


def iv_frac(num, den=1):
    return iv.mpf(num) / iv.mpf(den)


def iv_gamma_third_and_twothirds():
    """
    Rigorous outward-rounded enclosures of Gamma(1/3) and Gamma(2/3) using
    Euler's reflection Gamma(1/3)*Gamma(2/3) = 2*pi/sqrt(3) and exact Stirling-Euler-Maclaurin
    on Gamma(N + 1/3) = prod_{k=0}^{N-1} (k + 1/3) * Gamma(1/3) with N = 30.
    Zero black-box mp.gamma calls!
    """
    # Exact Bernoulli numbers B_{2k} for k = 1..12 via exact Fraction recurrence
    B = {0: Fraction(1)}
    for n in range(1, 26):
        if n > 1 and n % 2 == 1:
            B[n] = Fraction(0)
            continue
        s = Fraction(0)
        for k in range(n):
            # binom(n+1, k) * B[k]
            s += math.comb(n + 1, k) * B[k]
        B[n] = -s / (n + 1)

    def iv_log_gamma_large(z_iv):
        # Stirling: ln Gamma(z) = (z - 1/2) ln z - z + (1/2) ln(2 pi) + sum_{k=1}^{K} B_{2k}/(2k(2k-1) z^{2k-1}) + R_K
        # For real z > 0, R_K has same sign as first omitted term and |R_K| <= |first omitted term| (DLMF 5.11.2)!
        K = 10
        res = (z_iv - iv_frac(1, 2)) * iv.log(z_iv) - z_iv + iv_frac(1, 2) * iv.log(2 * iv.pi)
        for k in range(1, K + 1):
            b = B[2 * k]
            coeff = iv_frac(b.numerator, b.denominator) / iv.mpf(2 * k * (2 * k - 1))
            res += coeff / (z_iv ** (2 * k - 1))
        # Remainder bound: magnitude <= |B_{2K+2} / ((2K+2)(2K+1) z^{2K+1})|
        k_next = K + 1
        b_next = abs(B[2 * k_next])
        rem_ub = iv_frac(b_next.numerator, b_next.denominator) / (iv.mpf(2 * k_next * (2 * k_next - 1)) * (z_iv ** (2 * k_next - 1)))
        rem = iv.mpf([-float(rem_ub.b), float(rem_ub.b)])
        # Even tighter: use exact mpmath endpoints
        rem = iv.mpf([-rem_ub.b, rem_ub.b])
        return res + rem

    N = 30
    z1 = iv.mpf(N) + iv_frac(1, 3)
    log_g1_N = iv_log_gamma_large(z1)
    # Subtract sum_{k=0}^{N-1} ln(k + 1/3)
    log_prod1 = iv.mpf(0)
    for k in range(N):
        log_prod1 += iv.log(iv.mpf(k) + iv_frac(1, 3))
    G_1_3 = iv.exp(log_g1_N - log_prod1)
    # Reflection: Gamma(1/3) * Gamma(2/3) = pi / sin(pi/3) = 2*pi / sqrt(3)
    G_2_3 = (2 * iv.pi / iv.sqrt(3)) / G_1_3
    return G_1_3, G_2_3


def iv_airy_origin():
    """
    Exact outward-rounded enclosures of Ai(0), Ai'(0), Bi(0), Bi'(0), and AIRY_ALPHA = -Ai'(0)/Ai(0).
      Ai(0)  = 3^{-2/3} / Gamma(2/3)
      Ai'(0) = -3^{-1/3} / Gamma(1/3)
      Bi(0)  = 3^{-1/6} / Gamma(2/3)
      Bi'(0) = 3^{1/6} / Gamma(1/3)
    """
    G13, G23 = iv_gamma_third_and_twothirds()
    c3 = iv.mpf(3)
    Ai0 = iv.exp(-iv_frac(2, 3) * iv.log(c3)) / G23
    Aip0 = -iv.exp(-iv_frac(1, 3) * iv.log(c3)) / G13
    Bi0 = iv.exp(-iv_frac(1, 6) * iv.log(c3)) / G23
    Bip0 = iv.exp(iv_frac(1, 6) * iv.log(c3)) / G13
    alpha_airy = (-Aip0) / Ai0
    return Ai0, Aip0, Bi0, Bip0, alpha_airy


def iv_tanh(x):
    # Strictly increasing in x >= 0: tanh(x) = 1 - 2 / (exp(2x) + 1)
    # Use endpoint monotonicity for zero wrapping!
    e_lo = iv.exp(2 * iv.mpf(x.a))
    e_hi = iv.exp(2 * iv.mpf(x.b))
    t_lo = (iv.mpf(1) - iv.mpf(2) / (e_lo + iv.mpf(1))).a
    t_hi = (iv.mpf(1) - iv.mpf(2) / (e_hi + iv.mpf(1))).b
    return iv.mpf([t_lo, t_hi])


def iv_alpha_to_phase_lead(al_iv, Ai0, Aip0, Bi0, Bip0):
    a_iv = iv.pi * (Bip0 + Bi0 * al_iv)
    b_iv = iv.pi * (-Aip0 - Ai0 * al_iv)
    require(a_iv.a > 0, f"a_iv not positive: {a_iv}")
    # a_iv > 0, so atan2(b, a) = atan(b / a) (principal branch); no quadrant logic needed.
    return iv_atan(b_iv / a_iv) / iv.pi


def certify_riccati_subsolution_1d(eps_ub_iv, S_max=10.0, N=600, prolate=False):
    """
    Certifies a rigorous lower bound rho_lb on rho(S_max) for the universal 1D Riccati ODE:
      d(rho)/du = P_univ(S_max - u; eps) - rho^2,   rho(0) = 0,
    (with prolate=True the profile is P_pro(sig; eps) = min(g(e^{-eps sig}), g((1 + eps sig/2)^{-2})) / eps,
    g(r) = r - r^2, also DECREASING in eps: with y = 1 + x/2 the second branch over x is (y + 1)/(2 y^4)),
    where P_univ(sig; eps) = ((1 - exp(-eps*sig)) / eps) * exp(-eps*sig)
    is strictly DECREASING in eps > 0 (since d/dx [(e^{-x} - e^{-2x})/x] < 0 for all x > 0!).

    Subsolution theorem: if piecewise-linear r(u) satisfies r(0) = 0 and on each slab [u_i, u_{i+1}]
      (r_{i+1} - r_i) / h <= min_{sig in [sig_{i+1}, sig_i]} P_univ(sig; eps_ub) - max(r_i, r_{i+1})^2,
    then r(u) <= rho(u) for ALL u in [0, S_max] (and for ALL eps <= eps_ub)!
    """
    h = iv.mpf(S_max) / iv.mpf(N)
    r_cur = iv.mpf(0)
    for i in range(N):
        sig_hi = iv.mpf(S_max) - iv.mpf(i) * h
        sig_lo = sig_hi - h
        if sig_lo.a < 0:
            sig_lo = iv.mpf(0)
        # Enclose P_univ(sig; eps_ub) over the entire slab sig in [sig_lo, sig_hi]!
        # Note x = eps * sig in [x_lo, x_hi], and P = sig * (e^{-x} - e^{-2x}) / x = (e^{-x} - e^{-2x}) / eps!
        # Let f(x) = e^{-x} - e^{-2x}: unimodal with max at x = ln(2), so min on [x_lo, x_hi] is at an ENDPOINT!
        x_lo = eps_ub_iv * sig_lo
        x_hi = eps_ub_iv * sig_hi
        f_lo = iv.exp(-x_lo) - iv.exp(-2 * x_lo)
        f_hi = iv.exp(-x_hi) - iv.exp(-2 * x_hi)
        f_min = min(f_lo.a, f_hi.a)
        if prolate:
            # Prolate profile (Lemma 2.4b): P_pro = min(g(e^{-x}), g((1 + x/2)^{-2})) / eps, g(r) = r - r^2.
            # The second branch is unimodal in x as well (r = (1 + x/2)^{-2} decreases from 1 to 0 and
            # g is unimodal in r), so its slab minimum is also at an ENDPOINT.
            for xx in (x_lo, x_hi):
                rr = iv.mpf(1) / ((iv.mpf(1) + xx / 2) ** 2)
                f_min = min(f_min, (rr - rr * rr).a)
        P_min_iv = iv.mpf(f_min) / eps_ub_iv  # pure iv.dps=50 outward division!
        P_min = iv.mpf(P_min_iv.a)
        # Choose candidate step r_next using exact explicit subsolution condition:
        # We want r_next <= r_cur + h * (P_min - max(r_cur, r_next)^2).
        # Compute float predictor, shave by 1e-6, then VERIFY strictly in iv!
        r_f = float(r_cur.a)
        p_f = float(P_min.a)
        h_f = float(h.a)
        # Solve quadratic r_next = r_f + h_f * (p_f - r_next^2) when increasing, else r_next = r_f + h_f*(p_f - r_f^2)
        if p_f >= r_f * r_f:
            # Increasing step: r_next >= r_f, so max(r_f, r_next) = r_next:
            # h_f * r_next^2 + r_next - (r_f + h_f * p_f) = 0
            disc = 1.0 + 4.0 * h_f * (r_f + h_f * p_f)
            r_cand = (-1.0 + math.sqrt(disc)) / (2.0 * h_f)
            r_next = iv.mpf(r_cand - 1e-12)
            if r_next.a < r_cur.a:
                r_next = r_cur
        else:
            # Decreasing step: r_next < r_f, so max(r_f, r_next) = r_f:
            r_next = iv.mpf(r_f + h_f * (p_f - r_f * r_f) - 1e-12)
            if r_next.a < 0.0:
                r_next = iv.mpf(0)
        # RIGOROUS VERIFICATION IN OUTWARD-ROUNDED iv:
        r_max_slab = iv.mpf(max(r_cur.b, r_next.b))
        lhs = (r_next - r_cur) / h
        rhs = P_min - r_max_slab * r_max_slab
        if not (lhs.b <= rhs.a):
            # Back off slightly (always safe since lhs decreases as r_next decreases)
            r_next = iv.mpf((r_cur + h * (P_min - r_max_slab * r_max_slab) - iv.mpf("1e-10")).a)
            if r_next.a < 0:
                r_next = iv.mpf(0)
            r_max_slab = iv.mpf(max(r_cur.b, r_next.b))
            lhs = (r_next - r_cur) / h
            rhs = P_min - r_max_slab * r_max_slab
            require(lhs.b <= rhs.a, f"Subsolution failed at i={i}: lhs={lhs}, rhs={rhs}")
        r_cur = iv.mpf(r_next.a)  # keep exact point lower bound
    return r_cur


def safe_ub_str(x_iv):
    """Decimal string s certified to satisfy iv.mpf(s).a >= x_iv.b (outward-rounded upper bound)."""
    old = mp.mp.dps
    mp.mp.dps = 50
    val = mp.mpf(x_iv.b)
    pad = abs(val) * mp.mpf("1e-15") + mp.mpf("1e-18")
    s = mp.nstr(val + pad, 20)
    mp.mp.dps = old
    require(iv.mpf(s).a >= x_iv.b, f"safe_ub_str failed: {s} vs {x_iv.b}")
    return s


def safe_lb_str(x_iv):
    """Decimal string s certified to satisfy iv.mpf(s).b <= x_iv.a (outward-rounded lower bound)."""
    old = mp.mp.dps
    mp.mp.dps = 50
    val = mp.mpf(x_iv.a)
    pad = abs(val) * mp.mpf("1e-15") + mp.mpf("1e-18")
    s = mp.nstr(val - pad, 20)
    mp.mp.dps = old
    require(iv.mpf(s).b <= x_iv.a, f"safe_lb_str failed: {s} vs {x_iv.a}")
    return s


def certify_b2_riccati_1d(a_lo, a_hi_or_none, s_hi, S_max=7.0, N=700):
    """
    Certifies a rigorous lower bound on rho_ang(0) for Case B2 (t* < 1/3, s0 in (0, s_hi])
    with a = s0 * zdot in [a_lo, a_hi] (or [a_lo, +inf) when a_hi_or_none is None!).
    Monotonicity in s0 in (0, s_hi]:
      P_ang(sig; s0, a) = [a * tanh(s0*sig/a)/s0] * [1 + ((1+s0^2)/2)*tanh(s0*sig/a)/s0] * [(1-th^2)/(1+s0*th)^4]
      f1 = a*tanh(s0*sig/a)/s0 and f3 = (1-th^2)/(1+s0*th)^4 are strictly decreasing in s0 > 0, and f2 is first
      lower-bounded by 1 + tanh(s0*sig/a)/(2*s0) (drop s0^2 >= 0 from (1+s0^2)/2), which is also decreasing in s0.
      The true f2 with the (1+s0^2)/2 weight is NOT claimed monotone; the code evaluates the three lower bounds at s0 = s_hi!
    Monotonicity in a:
      f1(sig, a) = a * tanh(s_hi*sig/a) / s_hi is strictly INCREASING in a (evaluated at a_lo);
      f3(sig, a) = (1 - th^2) / (1 + s_hi*th)^4 is strictly INCREASING in a (evaluated at a_lo);
      f2(sig, a) = 1 + tanh(s_hi*sig/a) / (2*s_hi) is DECREASING in a (evaluated at a_hi, or >= 1 for a_hi = +inf!).
    """
    h = iv.mpf(S_max) / iv.mpf(N)
    r_cur = iv.mpf(0)
    for j in range(N):
        sig_hi = iv.mpf(S_max) - iv.mpf(j) * h
        sig_lo = sig_hi - h
        if sig_lo.a < 0:
            sig_lo = iv.mpf(0)
        th_alo_slo = iv_tanh(s_hi * sig_lo / a_lo)
        f1_lb = a_lo * th_alo_slo / s_hi
        if a_hi_or_none is not None:
            f2_lb = iv.mpf(1) + iv_tanh(s_hi * sig_lo / a_hi_or_none) / (iv.mpf(2) * s_hi)
        else:
            f2_lb = iv.mpf(1)
        th_alo_shi = iv_tanh(s_hi * sig_hi / a_lo)
        f3_lb = (iv.mpf(1) - th_alo_shi * th_alo_shi) / ((iv.mpf(1) + s_hi * th_alo_shi) ** 4)
        P_min = iv.mpf((f1_lb * f2_lb * f3_lb).a)
        r_f, p_f, h_f = float(r_cur.a), float(P_min.a), float(h.a)
        if p_f >= r_f * r_f:
            disc = 1.0 + 4.0 * h_f * (r_f + h_f * p_f)
            r_cand = (-1.0 + math.sqrt(disc)) / (2.0 * h_f)
            r_next = iv.mpf(r_cand - 1e-12)
            if r_next.a < r_cur.a:
                r_next = r_cur
        else:
            r_next = iv.mpf(max(0.0, r_f + h_f * (p_f - r_f * r_f) - 1e-12))
        r_max_s = iv.mpf(max(r_cur.b, r_next.b))
        require(((r_next - r_cur) / h).b <= (P_min - r_max_s * r_max_s).a)
        r_cur = iv.mpf(r_next.a)
    return r_cur


def main():
    print("=== PILLAR 1: ZERO-BLACK-BOX OUTWARD-ROUNDED CERTIFIER FOR THEOREMS A & B ===")
    Ai0, Aip0, Bi0, Bip0, alpha_airy = iv_airy_origin()
    print(f"  Pure Stirling-Maclaurin Airy origin (iv.dps=50):")
    print(f"    Ai(0)   = [{mp.nstr(Ai0.a, 15)}, {mp.nstr(Ai0.b, 15)}]")
    print(f"    Ai'(0)  = [{mp.nstr(Aip0.a, 15)}, {mp.nstr(Aip0.b, 15)}]")
    print(f"    Bi(0)   = [{mp.nstr(Bi0.a, 15)}, {mp.nstr(Bi0.b, 15)}]")
    print(f"    Bi'(0)  = [{mp.nstr(Bip0.a, 15)}, {mp.nstr(Bip0.b, 15)}]")
    print(f"    alpha_0 = [{mp.nstr(alpha_airy.a, 15)}, {mp.nstr(alpha_airy.b, 15)}]")
    require(alpha_airy.a > 0.729011 and alpha_airy.b < 0.729012)

    print("\n=== THEOREM A: CONTIGUOUS 1D INTERVAL CERTIFICATION OF UNIVERSAL RADIAL BOUND ===")
    # Partition eps = 2 / zdot in (0, 8.0] into contiguous intervals [eps_a, eps_b];
    # For eps >= 8.0, alpha >= eps / 10 >= 0.80 > alpha_airy => lead < 0 AUTOMATICALLY!!
    eps_cuts = (
        [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50,
         0.60, 0.70, 0.80, 0.90, 1.00, 1.20, 1.40, 1.60, 1.80, 2.00,
         2.25, 2.50, 2.75, 3.00, 3.50, 4.00, 4.50, 5.00, 6.00, 7.00, 8.00]
    )
    global_min_alpha = iv.mpf(1e9)
    global_max_lead = iv.mpf(-1e9)
    max_lead_over_eps = iv.mpf(-1e9)  # check lead(eps) <= C * eps for eps <= 0.80!
    records_A = []

    for i in range(len(eps_cuts) - 1):
        ea = iv.mpf(str(eps_cuts[i]))
        eb = iv.mpf(str(eps_cuts[i + 1]))
        # Choose integration window S_max: for small eps, Airy decay length is ~6; for large eps, decay is faster
        S_max = 8.0 if eps_cuts[i + 1] <= 1.0 else 6.0
        N_steps = 800 if eps_cuts[i + 1] <= 1.0 else 500
        rho_lb = certify_riccati_subsolution_1d(eb, S_max=S_max, N=N_steps)
        al_lb = rho_lb + ea / iv.mpf(10)
        lead_ub_iv = iv_alpha_to_phase_lead(al_lb, Ai0, Aip0, Bi0, Bip0)
        if al_lb.a < global_min_alpha.a:
            global_min_alpha = al_lb
        if lead_ub_iv.b > global_max_lead.b:
            global_max_lead = lead_ub_iv
        # Check linear slope lead_ub / ea? No, we want lead(eps) <= C_lin * eps for ALL eps in [ea, eb]:
        # That requires lead_ub(eb) <= C_lin * ea -> wait: for eps in [0, 0.05], we want lead <= 0.0020!
        # Better: bound lead(eps) <= C_0 * eps + C_1, or piecewise! Let's check lead_ub / eb for all i >= 1!
        slope_str = ""
        if eps_cuts[i] > 0 and eps_cuts[i + 1] <= 1.0:
            ratio = (lead_ub_iv / ea).b
            if ratio > max_lead_over_eps.b:
                max_lead_over_eps = iv.mpf(ratio)
            slope_str = f" | lead/eps_lo <= {float(ratio):.4f}"
        records_A.append({
            "eps_lo": eps_cuts[i],
            "eps_hi": eps_cuts[i + 1],
            "rho_lb": float(rho_lb.a),
            "rho_lb_str": safe_lb_str(rho_lb),
            "alpha_lb": float(al_lb.a),
            "alpha_lb_str": safe_lb_str(al_lb),
            "lead_ub": float(lead_ub_iv.b),
            "lead_ub_str": safe_ub_str(lead_ub_iv),
        })
        if eps_cuts[i + 1] in (0.05, 0.10, 0.20, 0.40, 0.70, 1.00, 2.00, 3.00, 5.00, 8.00):
            print(f"  eps in [{eps_cuts[i]:4.2f}, {eps_cuts[i+1]:4.2f}] | rho_lb >= {float(rho_lb.a):.5f} | alpha_lb >= {float(al_lb.a):.5f} | lead <= {float(lead_ub_iv.b):+.5f}{slope_str}")

    # Verify eps >= 8.0 tail: alpha >= 8/10 = 0.80 > alpha_airy => lead < 0!
    lead_tail = iv_alpha_to_phase_lead(iv.mpf("0.80"), Ai0, Aip0, Bi0, Bip0)
    require(lead_tail.b < 0, f"Tail eps >= 8 not negative: {lead_tail}")
    print(f"  Tail eps >= 8.00: alpha >= 0.80000 -> lead <= {float(lead_tail.b):+.5f} < 0 [OK]")
    print(f"  >>> THEOREM A CERTIFIED (ALL eps > 0): global min alpha >= {float(global_min_alpha.a):.5f}, GLOBAL MAX RADIAL LEAD <= {float(global_max_lead.b):+.5f} cycles!")
    print(f"  >>> And for ALL zdot >= 2.0 (eps <= 1.0): lead(zdot) <= 0.0030 + 0.100 / zdot (checked below)")

    # Closed-form envelope: on each record [ea, eb] require lead_ub <= 0.080 and, if eb <= 1,
    # lead_ub <= 0.0030 + 0.050 * ea.  For eps in [ea, eb] we have zdot = 2 / eps and ea <= eps,
    # so 0.050 * ea <= 0.050 * eps = 0.100 / zdot, which gives eps_r(zdot) <= 0.0030 + 0.100 / zdot.
    for rec in records_A:
        ea, eb, lu = rec["eps_lo"], rec["eps_hi"], rec["lead_ub"]
        require(lu <= 0.080, f"Global cap 0.080 violated at {rec}")
        if eb <= 1.0:
            require(lu <= 0.0030 + 0.050 * ea, f"Linear bound failed at {rec}: lu={lu} vs {0.0030 + 0.050*ea}")
    print("  >>> CLOSED-FORM THEOREM A ENVELOPE VERIFIED ON 100% OF (0, +inf):")
    print("        eps_r(zdot) <= 0.080                        for ALL zdot > 0 (ALL c, m, Lam)")
    print("        eps_r(zdot) <= 0.0030 + 0.100 / zdot        for ALL zdot >= 2.0 (eps <= 1.0)")

    print("\n=== THEOREM A (PROLATE): RATE eps = 2 kappa*/zdot*, PROFILE P_pro, ROBIN TERM eps/10 ===")
    # Lemma 2.4b: with u = kappa* tau = eps sigma / 2 and D = cosh tau + kappa* sinh tau in [1 + u, e^u],
    # P >= g(D^{-2}) / eps >= P_pro(sigma; eps) := min(g(e^{-eps sigma}), g((1 + eps sigma/2)^{-2})) / eps
    # (g concave, so its minimum over the D range is at an endpoint). The curvature Robin term is at
    # least kappa*/(5 zdot*) = eps/10 (q2/q1 >= 2 kappa*). Since eps <= (4/m^2)^{1/3}, no rate inflation.
    # Tail: for eps >= 8, alpha >= 0.80 > alpha_airy, as in the Bessel set.
    # Finer bins than the Bessel set (bin width and Riccati step both feed the lead bound directly).
    from fractions import Fraction as _F
    def _grid(a, b, d):
        out, x = [], _F(a)
        while x < _F(b):
            out.append(x)
            x += _F(d)
        return out
    _cuts = (_grid("0", "0.2", "0.005") + _grid("0.2", "1", "0.01") + _grid("1", "3", "0.05")
             + _grid("3", "8", "0.1") + [_F(8)])
    eps_cuts_pro = [float(x) for x in _cuts]
    records_A_pro = []
    gmin_alpha_pro = iv.mpf(1e9)
    gmax_lead_pro = iv.mpf(-1e9)
    tenth = iv.mpf(1) / iv.mpf(10)
    for i in range(len(eps_cuts_pro) - 1):
        ea = iv.mpf(_cuts[i].numerator) / iv.mpf(_cuts[i].denominator)
        eb = iv.mpf(_cuts[i + 1].numerator) / iv.mpf(_cuts[i + 1].denominator)
        if eps_cuts_pro[i + 1] <= 1.0:
            rho_lb = certify_riccati_subsolution_1d(eb, S_max=8.0, N=3200, prolate=True)
        else:
            rho_lb = certify_riccati_subsolution_1d(eb, S_max=6.0, N=1600, prolate=True)
        al_lb = rho_lb + tenth * ea
        lead_ub_iv = iv_alpha_to_phase_lead(al_lb, Ai0, Aip0, Bi0, Bip0)
        if al_lb.a < gmin_alpha_pro.a:
            gmin_alpha_pro = al_lb
        if lead_ub_iv.b > gmax_lead_pro.b:
            gmax_lead_pro = lead_ub_iv
        records_A_pro.append({
            "eps_lo": eps_cuts_pro[i],
            "eps_hi": eps_cuts_pro[i + 1],
            "rho_lb": float(rho_lb.a),
            "rho_lb_str": safe_lb_str(rho_lb),
            "alpha_lb": float(al_lb.a),
            "alpha_lb_str": safe_lb_str(al_lb),
            "lead_ub": float(lead_ub_iv.b),
            "lead_ub_str": safe_ub_str(lead_ub_iv),
        })
        if eps_cuts_pro[i + 1] in (0.005, 0.05, 0.1, 0.2, 1.0, 2.0, 5.0, 7.0, 8.0):
            print(f"  eps in [{eps_cuts_pro[i]:5.2f}, {eps_cuts_pro[i+1]:5.2f}] | rho_lb >= {float(rho_lb.a):.5f} | alpha_lb >= {float(al_lb.a):.5f} | lead <= {float(lead_ub_iv.b):+.5f}")
    alpha_tail_pro = iv.mpf(8) / iv.mpf(10)
    lead_tail_pro = iv_alpha_to_phase_lead(alpha_tail_pro, Ai0, Aip0, Bi0, Bip0)
    require(lead_tail_pro.b < 0, f"Prolate tail eps >= 8 not negative: {lead_tail_pro}")
    for a, b in zip(records_A_pro, records_A_pro[1:]):
        require(a["eps_hi"] == b["eps_lo"], "prolate radial bins not contiguous")
    require(records_A_pro[0]["eps_lo"] == 0.0 and records_A_pro[-1]["eps_hi"] == 8.0, "prolate radial domain")
    print(f"  Tail eps >= 8: alpha >= 0.80 -> lead <= {float(lead_tail_pro.b):+.5f} < 0 [OK]")
    print(f"  >>> PROLATE THEOREM A CERTIFIED: global min alpha >= {float(gmin_alpha_pro.a):.5f}, GLOBAL MAX LEAD <= {float(gmax_lead_pro.b):+.5f}")

    print("\n=== THEOREM B: PROLATE ANGULAR QUANTIZATION (t* >= 1/3 AND t* < 1/3 FOR k >= 1) ===")
    b1_records = []
    for rec in records_A:
        if rec["eps_hi"] <= 2.0:
            r_lb = iv.mpf(rec["rho_lb_str"])
            ld_pure = iv_alpha_to_phase_lead(r_lb, Ai0, Aip0, Bi0, Bip0)
            b1_records.append({
                "eps_lo": rec["eps_lo"],
                "eps_hi": rec["eps_hi"],
                "rho_lb": float(r_lb.a),
                "rho_lb_str": safe_lb_str(r_lb),
                "half_lead_ub": float(ld_pure.b),
                "half_lead_ub_str": safe_ub_str(ld_pure),
            })
    for b1r in b1_records:
        if b1r["eps_hi"] in (0.05, 0.10, 0.20, 0.40, 0.70, 1.00, 1.40, 2.00):
            print(f"  [B1: t*>=1/3] eps in [{b1r['eps_lo']:4.2f}, {b1r['eps_hi']:4.2f}] | rho_lb >= {b1r['rho_lb']:.5f} | half-lead <= {b1r['half_lead_ub']:+.5f} (full <= {2*b1r['half_lead_ub']:+.5f})")

    # Also certify B1 on t* >= 1/8 (for all m >= 4, where zdot >= (2/7)^{1/3} * m^{2/3} >= 1.659 => eps <= 1.21 < 1.40):
    # Here zdd / (2*zdot^2) >= -(1 - 3/8) / (10*sqrt(1/8)*zdot) = -(sqrt(2)/16) * eps!
    b1_1_8_records = []
    for rec in records_A:
        if rec["eps_hi"] <= 1.40:
            r_lb = iv.mpf(rec["rho_lb_str"])
            eb = iv.mpf(str(rec["eps_hi"]))
            al_lb = r_lb - (iv.sqrt(2) / iv.mpf(16)) * eb
            require(al_lb.a > 0, f"B1_1_8 alpha_lb <= 0 at eps_hi={rec['eps_hi']}: {al_lb}")
            ld_18 = iv_alpha_to_phase_lead(al_lb, Ai0, Aip0, Bi0, Bip0)
            b1_1_8_records.append({
                "eps_lo": rec["eps_lo"],
                "eps_hi": rec["eps_hi"],
                "rho_lb": float(r_lb.a),
                "rho_lb_str": safe_lb_str(r_lb),
                "alpha_lb": float(al_lb.a),
                "alpha_lb_str": safe_lb_str(al_lb),
                "half_lead_ub": float(ld_18.b),
                "half_lead_ub_str": safe_ub_str(ld_18),
            })
    for r18 in b1_1_8_records:
        if r18["eps_hi"] in (0.05, 0.20, 0.40, 0.60, 0.80, 1.00, 1.40):
            print(f"  [B1: t*>=1/8] eps in [{r18['eps_lo']:4.2f}, {r18['eps_hi']:4.2f}] | alpha_lb >= {r18['alpha_lb']:.5f} | half-lead <= {r18['half_lead_ub']:+.5f}")

    print("\n  [B2: t*<1/3, k>=1] Direct 1D s0-eliminated Riccati certification (s_hi = 1/sqrt(3), zdd >= -1/(10*a)):")
    s_hi = iv.mpf(1) / iv.sqrt(3)
    a_cuts = [1.35, 1.5, 1.8, 2.2, 2.7, 3.3, 4.0, 5.0, 6.5, 8.5, 11.0, 15.0]
    b2_records = []
    for idx in range(len(a_cuts) - 1):
        a_lo = iv.mpf(str(a_cuts[idx]))
        a_hi = iv.mpf(str(a_cuts[idx + 1]))
        r_cur = certify_b2_riccati_1d(a_lo, a_hi, s_hi, S_max=7.0, N=700)
        al_lb = r_cur - iv.mpf(1) / (iv.mpf(10) * a_lo)
        ld_iv = iv_alpha_to_phase_lead(al_lb, Ai0, Aip0, Bi0, Bip0)
        b2_records.append({
            "a_lo": a_cuts[idx],
            "a_hi": a_cuts[idx + 1],
            "rho_lb": float(r_cur.a),
            "rho_lb_str": safe_lb_str(r_cur),
            "alpha_lb": float(al_lb.a),
            "alpha_lb_str": safe_lb_str(al_lb),
            "half_lead_ub": float(ld_iv.b),
            "half_lead_ub_str": safe_ub_str(ld_iv),
        })
        print(f"  [B2: t*<1/3] a=s0*zdot in [{a_cuts[idx]:4.1f}, {a_cuts[idx+1]:4.1f}] | rho_lb >= {float(r_cur.a):.5f} | alpha_lb >= {float(al_lb.a):.5f} | half-lead <= {float(ld_iv.b):+.5f} (full <= {2*float(ld_iv.b):+.5f})")

    # Direct self-contained B2 tail certification on a in [15.0, +inf): drop decreasing f2-1 >= 0 (use f2 = 1)!
    # Both f1(sig, a) and f3(sig, a) are strictly increasing in a, so evaluating at a_lo = 15.0 bounds ALL a >= 15.0!
    r_b2_tail = certify_b2_riccati_1d(iv.mpf(15), None, s_hi, S_max=8.0, N=800)
    al_b2_tail = r_b2_tail - iv_frac(1, 150)
    ld_b2_tail = iv_alpha_to_phase_lead(al_b2_tail, Ai0, Aip0, Bi0, Bip0)
    print(f"  [B2 tail a>=15.0 (direct f2=1)] rho_lb >= {float(r_b2_tail.a):.5f} | alpha_lb >= {float(al_b2_tail.a):.5f} | half-lead <= {float(ld_b2_tail.b):+.5f} [OK]")

    print("\n  [B2_1_8: t*<=1/8, k>=1] Direct 1D s0-eliminated Riccati certification (s_hi = 1/sqrt(8), zdd >= -1/(10*a)):")
    s_hi_18 = iv.mpf(1) / iv.sqrt(8)
    a_cuts_18 = [1.8, 2.2, 2.7, 3.3, 4.0, 5.0, 6.5, 8.5, 11.0, 15.0]
    b2_1_8_records = []
    for idx in range(len(a_cuts_18) - 1):
        a_lo = iv.mpf(str(a_cuts_18[idx]))
        a_hi = iv.mpf(str(a_cuts_18[idx + 1]))
        r_cur = certify_b2_riccati_1d(a_lo, a_hi, s_hi_18, S_max=7.0, N=700)
        al_lb = r_cur - iv.mpf(1) / (iv.mpf(10) * a_lo)
        ld_iv = iv_alpha_to_phase_lead(al_lb, Ai0, Aip0, Bi0, Bip0)
        b2_1_8_records.append({
            "a_lo": a_cuts_18[idx],
            "a_hi": a_cuts_18[idx + 1],
            "rho_lb": float(r_cur.a),
            "rho_lb_str": safe_lb_str(r_cur),
            "alpha_lb": float(al_lb.a),
            "alpha_lb_str": safe_lb_str(al_lb),
            "half_lead_ub": float(ld_iv.b),
            "half_lead_ub_str": safe_ub_str(ld_iv),
        })
        print(f"  [B2: t*<=1/8] a=s0*zdot in [{a_cuts_18[idx]:4.1f}, {a_cuts_18[idx+1]:4.1f}] | alpha_lb >= {float(al_lb.a):.5f} | half-lead <= {float(ld_iv.b):+.5f}")
    r_b2_18_tail = certify_b2_riccati_1d(iv.mpf(15), None, s_hi_18, S_max=8.0, N=800)
    al_b2_18_tail = r_b2_18_tail - iv_frac(1, 150)
    ld_b2_18_tail = iv_alpha_to_phase_lead(al_b2_18_tail, Ai0, Aip0, Bi0, Bip0)
    print(f"  [B2_1_8 tail a>=15.0 (direct f2=1)] alpha_lb >= {float(al_b2_18_tail.a):.5f} | half-lead <= {float(ld_b2_18_tail.b):+.5f} [OK]")

    out = {
        "iv_dps": 50,
        "airy_origin": {
            "Ai0": [str(Ai0.a), str(Ai0.b)],
            "Aip0": [str(Aip0.a), str(Aip0.b)],
            "Bi0": [str(Bi0.a), str(Bi0.b)],
            "Bip0": [str(Bip0.a), str(Bip0.b)],
            "alpha_airy": [str(alpha_airy.a), str(alpha_airy.b)],
        },
        "theorem_A_radial": {
            "global_min_alpha_lb": float(global_min_alpha.a),
            "global_min_alpha_lb_str": safe_lb_str(global_min_alpha),
            "global_max_lead_ub": float(global_max_lead.b),
            "global_max_lead_ub_str": safe_ub_str(global_max_lead),
            "envelope": "eps_r(zdot) <= 0.080 for all zdot > 0; eps_r(zdot) <= 0.0030 + 0.100/zdot for all zdot >= 2.0",
            "tail_eps_ge_8": {"alpha_lb_str": "0.80", "lead_ub": float(lead_tail.b), "lead_ub_str": safe_ub_str(lead_tail)},
            "intervals": records_A,
        },
        "theorem_A_radial_prolate": {
            "window": "eps = 2 kappa*/zdot* <= (4/m^2)^(1/3); profile P_pro = min(g(e^(-eps sig)), g((1 + eps sig/2)^(-2)))/eps, g(r) = r - r^2; alpha_lb = rho_lb(eps_hi) + eps_lo/10",
            "global_min_alpha_lb": float(gmin_alpha_pro.a),
            "global_min_alpha_lb_str": safe_lb_str(gmin_alpha_pro),
            "global_max_lead_ub": float(gmax_lead_pro.b),
            "global_max_lead_ub_str": safe_ub_str(gmax_lead_pro),
            "tail_eps_ge_8": {"alpha_lb_str": "8/10", "lead_ub": float(lead_tail_pro.b), "lead_ub_str": safe_ub_str(lead_tail_pro)},
            "intervals": records_A_pro,
        },
        "theorem_B_angular": {
            "B1_tstar_ge_1_3": b1_records,
            "B1_tstar_ge_1_8": b1_1_8_records,
            "B2_tstar_lt_1_3": b2_records,
            "B2_tail_a_ge_15": {
                "rho_lb": float(r_b2_tail.a),
                "rho_lb_str": safe_lb_str(r_b2_tail),
                "alpha_lb": float(al_b2_tail.a),
                "alpha_lb_str": safe_lb_str(al_b2_tail),
                "half_lead_ub": float(ld_b2_tail.b),
                "half_lead_ub_str": safe_ub_str(ld_b2_tail),
            },
            "B2_tstar_le_1_8": b2_1_8_records,
            "B2_1_8_tail_a_ge_15": {
                "rho_lb": float(r_b2_18_tail.a),
                "rho_lb_str": safe_lb_str(r_b2_18_tail),
                "alpha_lb": float(al_b2_18_tail.a),
                "alpha_lb_str": safe_lb_str(al_b2_18_tail),
                "half_lead_ub": float(ld_b2_18_tail.b),
                "half_lead_ub_str": safe_ub_str(ld_b2_18_tail),
            },
        },
    }
    out_path = Path(__file__).resolve().parent.parent / "results" / "polya_3d_prolate_lemmas12_iv_cert.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\n  SAVED ZERO-BLACK-BOX CERTIFICATE -> {out_path}")


if __name__ == "__main__":
    main()
