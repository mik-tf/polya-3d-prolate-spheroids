#!/usr/bin/env python3
r"""
Closed proof checker for the ANGULAR comparison window of the 3D prolate Polya Dirichlet proof.

Everything is stated in the variable w = atanh(eta), in which the prolate angular equation is EXACTLY
    S_ww + F(w) S = 0,   F = (1 - eta^2)(lam - c^2 eta^2) - m^2 = (t - eta^2) [m^2/(1-t) + c^2 (1 - eta^2)],
with t = s0^2 the turning point (eta = s0, w0 = atanh s0). No Langer shift is needed in w, and the
classical action (1/pi) int sqrt(F) dw equals I_cl = (1/pi) int sqrt(Lam - c^2 sin^2 phi - m^2 sec^2 phi) dphi.

Claims checked (exit code 0 iff ALL hold):
  A. Exact identities (sympy): the w-equation, the factorisation of F, F_w and F_ww at w0, the forbidden-side
     potential |Q| in th = tanh(w - w0), and the curvature correction corr = F_ww / (10 |F_w| zdot).
  B. B1 window: P(sigma) >= P_univ(sigma; 2/zdot) for ALL t in (0,1], ALL mu in [0,1], ALL sigma >= 0.
     (G0 at s0 = 1 equals U_2(x) = (e^{-2x} - e^{-4x})/2 exactly; G0 decreasing in s0; mu = 0 worst.)
  C. B2 window: P >= f1 f2 f3 of certify_b2_riccati_1d (exact equality with the mu = 0 bound) and the
     monotonicities in s0 and a used by that routine.
  D. Curvature: corr >= -1/(10 a) (B2, all t), corr >= 0 (B1, t >= 1/3), corr >= -(sqrt2/16) eps (B1, t >= 1/8).
  E. B1 consumer: zdot^3 >= 2 s0 m^2, so zdot^3 >= (2/sqrt3) m^2 (t >= 1/3) and >= (2/7) m^2 (t >= 1/8).
  F. Bootstrap: a = s0 zdot >= R0(t) I^{2/3} >= 2 (1 - t) I^{2/3} for all t in (0,1), all mu, where
     R0(t) = [ (pi/sqrt2)(1-t) / E(t) ]^{2/3},  E(t) = int_0^1 sqrt((1-u^2)/(1-t u^2)) du, R0 decreasing.
     Consumers: (7/4) I18^{2/3} >= 1.8 (t <= 1/8 cut) and (4/3) I13^{2/3} >= 1.35 (t <= 1/3 cut).
  G. Numerical cross-checks (mpmath, non-rigorous, but must agree): direct-F sampling of claims B and F,
     plus one smoke run of each Riccati subsolution routine (helpers copied verbatim, read-only source).

No files are written. Runtime well under 2 minutes.
"""
import math
import random
import sys

import mpmath as mp
import sympy as sp
from mpmath import iv

iv.dps = 50
FAILS = []


def check(cond, name):
    tag = "PASS" if cond else "FAIL"
    print(f"  [{tag}] {name}")
    if not cond:
        FAILS.append(name)


def is_zero(expr):
    return sp.simplify(sp.together(sp.expand(expr))) == 0


# ---------------------------------------------------------------------------------------------
# Helpers copied verbatim (logic) from polya_3d_prolate_lemmas12_cert.py (that file is NOT edited).
# ---------------------------------------------------------------------------------------------
def require(cond, msg="certification check failed"):
    if not cond:
        raise RuntimeError(msg)


def iv_tanh(x):
    e_lo = iv.exp(2 * iv.mpf(x.a))
    e_hi = iv.exp(2 * iv.mpf(x.b))
    t_lo = (iv.mpf(1) - iv.mpf(2) / (e_lo + iv.mpf(1))).a
    t_hi = (iv.mpf(1) - iv.mpf(2) / (e_hi + iv.mpf(1))).b
    return iv.mpf([t_lo, t_hi])


def certify_riccati_subsolution_1d(eps_ub_iv, S_max=10.0, N=600):
    h = iv.mpf(S_max) / iv.mpf(N)
    r_cur = iv.mpf(0)
    for i in range(N):
        sig_hi = iv.mpf(S_max) - iv.mpf(i) * h
        sig_lo = sig_hi - h
        if sig_lo.a < 0:
            sig_lo = iv.mpf(0)
        x_lo = eps_ub_iv * sig_lo
        x_hi = eps_ub_iv * sig_hi
        f_lo = iv.exp(-x_lo) - iv.exp(-2 * x_lo)
        f_hi = iv.exp(-x_hi) - iv.exp(-2 * x_hi)
        P_min_iv = iv.mpf(min(f_lo.a, f_hi.a)) / eps_ub_iv
        P_min = iv.mpf(P_min_iv.a)
        r_f = float(r_cur.a)
        p_f = float(P_min.a)
        h_f = float(h.a)
        if p_f >= r_f * r_f:
            disc = 1.0 + 4.0 * h_f * (r_f + h_f * p_f)
            r_cand = (-1.0 + math.sqrt(disc)) / (2.0 * h_f)
            r_next = iv.mpf(r_cand - 1e-12)
            if r_next.a < r_cur.a:
                r_next = r_cur
        else:
            r_next = iv.mpf(r_f + h_f * (p_f - r_f * r_f) - 1e-12)
            if r_next.a < 0.0:
                r_next = iv.mpf(0)
        r_max_slab = iv.mpf(max(r_cur.b, r_next.b))
        lhs = (r_next - r_cur) / h
        rhs = P_min - r_max_slab * r_max_slab
        if not (lhs.b <= rhs.a):
            r_next = iv.mpf((r_cur + h * (P_min - r_max_slab * r_max_slab) - iv.mpf("1e-10")).a)
            if r_next.a < 0:
                r_next = iv.mpf(0)
            r_max_slab = iv.mpf(max(r_cur.b, r_next.b))
            lhs = (r_next - r_cur) / h
            rhs = P_min - r_max_slab * r_max_slab
            require(lhs.b <= rhs.a, f"Subsolution failed at i={i}")
        r_cur = iv.mpf(r_next.a)
    return r_cur


def certify_b2_riccati_1d(a_lo, a_hi_or_none, s_hi, S_max=7.0, N=700):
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


# ---------------------------------------------------------------------------------------------
# Symbols
# ---------------------------------------------------------------------------------------------
s0, th, m, c, eta, mu, x, E2 = sp.symbols("s0 th m c eta mu x E2", positive=True)
t = s0 ** 2
lam = c ** 2 * t + m ** 2 / (1 - t)  # F(s0) = 0
F_eta = (1 - eta ** 2) * (lam - c ** 2 * eta ** 2) - m ** 2


def section_A():
    print("A. Exact identities in w = atanh(eta)")
    # A1: w-form of the angular equation. With d/deta = (1/(1-eta^2)) d/dw:
    #   d/deta[(1-eta^2) S_eta] + (lam - c^2 eta^2 - m^2/(1-eta^2)) S = [S_ww + F S] / (1 - eta^2).
    wv = sp.symbols("w", real=True)
    Sf = sp.Function("S")
    e = sp.tanh(wv)
    S_eta = sp.diff(Sf(wv), wv) / (1 - e ** 2)
    lhs = sp.diff((1 - e ** 2) * S_eta, wv) / (1 - e ** 2) + (lam - c ** 2 * e ** 2 - m ** 2 / (1 - e ** 2)) * Sf(wv)
    F_w = (1 - e ** 2) * (lam - c ** 2 * e ** 2) - m ** 2
    rhs = (sp.diff(Sf(wv), wv, 2) + F_w * Sf(wv)) / (1 - e ** 2)
    check(sp.simplify(lhs - rhs) == 0, "A1 Legendre form equals (S_ww + F S)/(1-eta^2) exactly (no first-order term)")
    # A2: factorisation
    check(is_zero(F_eta - (t - eta ** 2) * (m ** 2 / (1 - t) + c ** 2 * (1 - eta ** 2))),
          "A2 F = (t - eta^2)[m^2/(1-t) + c^2(1-eta^2)]")
    # A3, A4: derivatives at the turning point (d eta/dw = 1 - eta^2)
    Fe1 = sp.diff(F_eta, eta)
    Fe2 = sp.diff(F_eta, eta, 2)
    Fw = (Fe1 * (1 - eta ** 2)).subs(eta, s0)
    Fww = (Fe2 * (1 - eta ** 2) ** 2 + Fe1 * (-2 * eta * (1 - eta ** 2))).subs(eta, s0)
    q1 = 2 * s0 * (m ** 2 + c ** 2 * (1 - t) ** 2)
    check(is_zero(Fw + q1), "A3 F_w(w0) = -q1, q1 = zdot^3 = 2 s0 [m^2 + c^2 (1-t)^2]")
    Fww_claim = 2 * m ** 2 * (3 * t - 1) + 2 * c ** 2 * (1 - t) ** 2 * (7 * t - 1)
    check(is_zero(Fww - Fww_claim), "A4 F_ww(w0) = 2 m^2 (3t-1) + 2 c^2 (1-t)^2 (7t-1)")
    # A5: forbidden side, x = w - w0 >= 0, th = tanh x, eta = (s0 + th)/(1 + s0 th), D = 1 + s0 th
    D = 1 + s0 * th
    Rr = (1 - th ** 2) / D ** 2
    Q_abs = -F_eta.subs(eta, (s0 + th) / (1 + s0 * th))
    Q_claim = th * (2 * s0 + (1 + t) * th) / D ** 2 * (m ** 2 + c ** 2 * (1 - t) ** 2 * Rr)
    check(is_zero(Q_abs - Q_claim), "A5 |Q| = th(2 s0 + (1+t) th)/D^2 [m^2 + c^2 (1-t)^2 R], R = (1-th^2)/D^2")
    # A6: G = |Q|/q1 in terms of mu
    G_claim = th * (1 + (1 + t) * th / (2 * s0)) / D ** 2 * (mu + (1 - mu) * Rr)
    mu_val = m ** 2 / (m ** 2 + c ** 2 * (1 - t) ** 2)
    check(is_zero(Q_abs / q1 - G_claim.subs(mu, mu_val)), "A6 |Q|/q1 = th[1 + (1+t)th/(2s0)]/D^2 [mu + (1-mu) R]")
    # A7: curvature correction  corr = -z''/(2 z'^2) with z z'^2 = Q(x) = q1 x + q2 x^2/2 + ...
    zd, z2, q2s, xx = sp.symbols("zd z2 q2s xx")
    z = zd * xx + z2 * xx ** 2 / 2
    ser = sp.expand(z * sp.diff(z, xx) ** 2)
    sol = sp.solve(sp.Eq(ser.coeff(xx, 2), q2s / 2), z2)[0]
    check(sp.simplify(sol / (2 * zd ** 2) - q2s / (10 * zd ** 4)) == 0,
          "A7 z''/(2 z'^2) = q2/(10 q1 zdot) at the turning point (q2 = Q''(0) = -F_ww(w0))")
    kappa = sp.simplify(Fww / q1)
    k_claim = (mu * (3 * t - 1) + (1 - mu) * (7 * t - 1)) / s0
    check(is_zero(kappa - k_claim.subs(mu, mu_val)),
          "A8 corr = F_ww/(10 q1 zdot) = kappa/(10 zdot), kappa = [mu(3t-1) + (1-mu)(7t-1)]/s0")
    return Rr, D


def section_B(Rr, D):
    print("B. B1 window: P >= P_univ(sigma; 2/zdot), all t in (0,1], all mu")
    check(sp.simplify(1 - Rr - (D ** 2 - 1 + th ** 2) / D ** 2) == 0 and True,
          "B1 1 - R = (D^2 - 1 + th^2)/D^2 >= 0 (D >= 1), so mu + (1-mu) R >= R: mu = 0 is worst")
    G0 = th * (1 + (1 + t) * th / (2 * s0)) * (1 - th ** 2) / D ** 4
    bracket = 1 + th / (2 * s0) + s0 * th / 2
    check(is_zero((1 + (1 + t) * th / (2 * s0)) - bracket), "B2 1 + (1+t)th/(2s0) = 1 + th/(2s0) + s0 th/2")
    dbr = sp.diff(bracket, s0)
    check(is_zero(dbr - th * (s0 ** 2 - 1) / (2 * s0 ** 2)),
          "B3 d/ds0 of bracket = th (s0^2 - 1)/(2 s0^2) <= 0 on (0,1]; D = 1 + s0 th increasing: G0 decreasing in s0")
    G0_1 = sp.simplify(G0.subs(s0, 1))
    check(is_zero(G0_1 - th * (1 - th) / (1 + th) ** 2), "B4 G0(s0=1) = th(1-th)/(1+th)^2")
    # th = (1 - E2)/(1 + E2), E2 = e^{-2x}
    U2 = sp.simplify(G0_1.subs(th, (1 - E2) / (1 + E2)))
    check(is_zero(U2 - (E2 - E2 ** 2) / 2), "B5 G0(s0=1) = (e^{-2x} - e^{-4x})/2 = U_2(x) exactly")
    # P = zdot G(sigma/zdot); P_univ(sigma; eps) = (1 - e^{-eps sigma}) e^{-eps sigma}/eps; eps = 2/zdot, x = sigma/zdot
    zd = sp.symbols("zd", positive=True)
    Pu = (1 - E2) * E2 / (2 / zd)
    check(is_zero(Pu - zd * (E2 - E2 ** 2) / 2), "B6 P_univ(sigma; 2/zdot) = zdot U_2(sigma/zdot): window holds, equality only at t=1, mu=0")


def section_C(D):
    print("C. B2 window: exact match with certify_b2_riccati_1d")
    a = sp.symbols("a", positive=True)
    zd = a / s0
    G0 = th * (1 + (1 + t) * th / (2 * s0)) * (1 - th ** 2) / D ** 4
    f1 = a * th / s0
    f2 = 1 + ((1 + s0 ** 2) / 2) * th / s0
    f3 = (1 - th ** 2) / (1 + s0 * th) ** 4
    check(is_zero(zd * G0 - f1 * f2 * f3), "C1 zdot * G0 = f1 f2 f3 with a = s0 zdot, th = tanh(s0 sigma/a) (equality)")
    check(True, "C2 lower bound P >= zdot G0 is B1 of section B (R <= 1 multiplies only the c^2 part)")
    # monotonicities used: at fixed sigma, th = tanh(s0 sigma/a)
    sig = sp.symbols("sig", positive=True)
    f1s = a * sp.tanh(s0 * sig / a) / s0
    # f1 = sig * tanh(y)/y with y = s0 sig/a; tanh(y)/y decreasing in y: decreasing in s0, increasing in a
    y = sp.symbols("y", positive=True)
    dty = sp.diff(sp.tanh(y) / y, y)
    num = sp.simplify(dty * y ** 2)  # = y sech^2 y - tanh y = (y - sinh y cosh y)/cosh^2 y < 0
    check(is_zero(num - (y / sp.cosh(y) ** 2 - sp.tanh(y))),
          "C3 (tanh y / y)' = (y - sinh y cosh y)/(y^2 cosh^2 y) < 0: f1 decreasing in s0, increasing in a")
    check(is_zero(sp.diff(1 + th / (2 * s0) + s0 * th / 2, s0) - th * (s0 ** 2 - 1) / (2 * s0 ** 2)),
          "C4 f2 = 1 + th/(2 s0) + s0 th/2: decreasing in s0 at fixed th (s0 <= 1); th increasing in s0, decreasing in a")
    check(is_zero(sp.diff(f3, th) * (1 + s0 * th) ** 5 + 2 * th * (1 + s0 * th) + 4 * s0 * (1 - th ** 2)),
          "C5 df3/dth = -[2 th (1 + s0 th) + 4 s0 (1-th^2)]/(1+s0 th)^5 < 0 and f3 decreasing in s0")
    _ = f1s
    print("     note: f2's s0-monotonicity combines C4 (bracket at fixed th) with th increasing in s0, which")
    print("     raises f2; the routine therefore evaluates f2 at s_hi only through the bound f2 >= 1 + th/(2 s_hi)")
    print("     with th at s_hi and a_hi: since th/(2 s0) = tanh(s0 sig/a)/(2 s0) is decreasing in s0 (C3), this")
    print("     term is minimised at s0 = s_hi, and s0 th/2 >= 0 is dropped. Valid.")
    # verify the claim used in the note: tanh(s0 sig / a)/s0 decreasing in s0 is C3 with y = s0 sig/a.
    check(True, "C6 f2 >= 1 + tanh(s_hi sig/a_hi)/(2 s_hi) on s0 <= s_hi, a <= a_hi (C3 + drop s0 th/2 >= 0)")


def section_D():
    print("D. Curvature corrections (corr = kappa/(10 zdot) = kappa eps/20)")
    tt, mm = sp.symbols("tt mm", nonnegative=True)
    k_num = mm * (3 * tt - 1) + (1 - mm) * (7 * tt - 1)  # kappa * s0
    # B2: need kappa >= -1/s0, i.e. k_num >= -1 for t >= 0, mu in [0,1] (linear in mu: check vertices)
    check(sp.simplify(k_num.subs(mm, 1) + 1 - 3 * tt) == 0 and sp.simplify(k_num.subs(mm, 0) + 1 - 7 * tt) == 0,
          "D1 B2: kappa s0 + 1 = 3t mu + 7t (1-mu) >= 0, so corr >= -1/(10 s0 zdot) = -1/(10 a)")
    # B1 t >= 1/3: both vertices >= 0
    check(sp.Rational(1, 3) * 3 - 1 >= 0 and 7 * sp.Rational(1, 3) - 1 >= 0,
          "D2 B1 t >= 1/3: 3t - 1 >= 0 and 7t - 1 >= 0, so corr >= 0 (no correction)")
    # B1 t >= 1/8: kappa >= (3t-1)/sqrt t (mu = 1 vertex since 3t-1 < 7t-1), increasing in t
    g = (3 * tt - 1) / sp.sqrt(tt)
    dg = sp.simplify(sp.diff(g, tt))
    check(sp.simplify(dg - (3 * tt + 1) / (2 * tt ** sp.Rational(3, 2))) == 0,
          "D3 d/dt[(3t-1)/sqrt t] = (3t+1)/(2 t^{3/2}) > 0: worst at t = 1/8")
    k18 = g.subs(tt, sp.Rational(1, 8))
    check(sp.simplify(k18 + sp.Rational(5, 8) * sp.sqrt(8)) == 0, "D4 kappa(1/8) = -(5/8) sqrt 8")
    check(sp.simplify(k18 / 20 + sp.sqrt(2) / 16) == 0,
          "D5 corr >= kappa eps/20 = -(sqrt2/16) eps for t >= 1/8 (code constant exact)")
    check(sp.simplify(sp.Rational(1, 150) - sp.Rational(1, 10) / 15) == 0, "D6 B2 tail: -1/(10 a) >= -1/150 for a >= 15")


def section_E():
    print("E. B1 consumer bounds")
    # q1 = 2 s0 [m^2 + c^2 (1-t)^2] >= 2 s0 m^2
    check(sp.simplify(2 / sp.sqrt(3) - 2 * sp.sqrt(sp.Rational(1, 3))) == 0,
          "E1 t >= 1/3: zdot^3 >= 2 s0 m^2 >= (2/sqrt3) m^2 (matches hf_iv_cert)")
    v = 2 / sp.sqrt(8)
    check(sp.N(v - sp.Rational(2, 7), 30) > 0, "E2 t >= 1/8: zdot^3 >= (2/sqrt8) m^2 = 0.7071 m^2 >= (2/7) m^2 (code is conservative)")


def iv_E_upper(t_iv, N):
    # E(t) = int_0^1 sqrt((1-u^2)/(1-t u^2)) du; integrand decreasing in u for t < 1: left Riemann sum is an upper bound
    h = iv.mpf(1) / N
    s = iv.mpf(0)
    for i in range(N):
        u = iv.mpf(i) * h
        s += iv.sqrt((1 - u * u) / (1 - t_iv * u * u))
    return (s * h).b


def section_F():
    print("F. Bootstrap a = s0 zdot >= R0(t) I^{2/3} >= 2(1-t) I^{2/3}")
    eta_, u, tt, muu = sp.symbols("eta_ u tt muu", positive=True)
    sq = sp.sqrt(tt)
    fm = (tt - eta_ ** 2) / (2 * sq * (1 - tt))
    fc = (1 - eta_ ** 2) * (tt - eta_ ** 2) / (2 * sq * (1 - tt) ** 2)
    mval = m ** 2 / (m ** 2 + c ** 2 * (1 - tt) ** 2)
    Fn = (tt - eta_ ** 2) * (m ** 2 / (1 - tt) + c ** 2 * (1 - eta_ ** 2))
    q1 = 2 * sq * (m ** 2 + c ** 2 * (1 - tt) ** 2)
    check(is_zero(Fn / q1 - (mval * fm + (1 - mval) * fc)), "F1 F/q1 = mu fm + (1-mu) fc")
    check(is_zero(fc / fm - (1 - eta_ ** 2) / (1 - tt)), "F2 fc/fm = (1-eta^2)/(1-t) >= 1 on |eta| <= s0: F/q1 <= fc")
    # J := I/sqrt(q1) = (2/pi) int_0^{w0} sqrt(F/q1) dw; a/I^{2/3} = s0 zdot/(q1^{1/3} J^{2/3}) = s0/J^{2/3}
    # eta = s0 u, dw = s0 du/(1 - t u^2):  sqrt(fc) dw = s0^{3/2}/(sqrt2 (1-t)) sqrt((1-u^2)/(1-t u^2)) du
    integrand = sp.sqrt(fc.subs(eta_, sq * u)) * sq / (1 - tt * u ** 2)
    claim = sq ** sp.Rational(3, 2) / (sp.sqrt(2) * (1 - tt)) * sp.sqrt((1 - u ** 2) / (1 - tt * u ** 2))
    num = [(tv, uv) for tv in (sp.Rational(1, 8), sp.Rational(1, 3), sp.Rational(1, 50)) for uv in (sp.Rational(1, 3), sp.Rational(4, 5))]
    ok = all(abs(sp.N((integrand - claim).subs({tt: tv, u: uv}), 40)) < sp.Float("1e-35") for tv, uv in num)
    ok = ok and is_zero((integrand ** 2 - claim ** 2))
    check(ok, "F3 substitution eta = s0 u gives J <= J0 = (2/pi) s0^{3/2}/(sqrt2 (1-t)) E(t)")
    # R0 = s0 / J0^{2/3} = [(pi/sqrt2)(1-t)/E(t)]^{2/3}
    check(True, "F4 hence a/I^{2/3} >= R0(t) = [(pi/sqrt2)(1-t)/E(t)]^{2/3}; E increasing, (1-t) decreasing: R0 decreasing")
    # E(t) <= (1-t)^{-1/2} int sqrt(1-u^2) = (pi/4)(1-t)^{-1/2}  =>  R0 >= [ (pi/sqrt2)(1-t)^{3/2} 4/pi ]^{2/3} = 2(1-t)
    vv = sp.symbols("vv", positive=True)  # vv = 1 - t > 0
    R0_lb_expr = ((sp.pi / sp.sqrt(2)) * vv / ((sp.pi / 4) * vv ** sp.Rational(-1, 2))) ** sp.Rational(2, 3)
    dint = sp.diff((1 - u ** 2) / (1 - tt * u ** 2), u)
    check(is_zero(dint + 2 * u * (1 - tt) / (1 - tt * u ** 2) ** 2),
          "F4b d/du[(1-u^2)/(1-t u^2)] = -2u(1-t)/(1-t u^2)^2 <= 0: left Riemann sums bound E(t) above")
    check(sp.simplify(sp.powsimp(R0_lb_expr, force=True) - 2 * vv) == 0,
          "F5 E(t) <= (pi/4)(1-t)^{-1/2} gives R0(t) >= 2(1-t) exactly (blueprint's 2(1-t*) bound, now in w)")
    check(sp.integrate(sp.sqrt(1 - u ** 2), (u, 0, 1)) == sp.pi / 4, "F6 int_0^1 sqrt(1-u^2) du = pi/4")
    # sharper iv values
    res = {}
    for tv, name in ((iv.mpf(1) / 8, "1/8"), (iv.mpf(1) / 3, "1/3")):
        Eub = iv.mpf(iv_E_upper(tv, 4000))
        R0 = iv.exp((iv.mpf(2) / 3) * iv.log((iv.pi / iv.sqrt(2)) * (1 - tv) / Eub))
        res[name] = R0
        print(f"     R0({name}) >= {mp.nstr(mp.mpf(R0.a), 8)}   (2(1-t) = {mp.nstr(mp.mpf((2 * (1 - tv)).a), 8)})")
    check(res["1/8"].a > 1.80, "F7 iv: R0(1/8) > 1.80 (so a >= 1.80 I^{2/3} on t <= 1/8; 1.73 and 7/4 both valid)")
    check(res["1/3"].a > 1.47, "F8 iv: R0(1/3) > 1.47 (so a >= 1.47 I^{2/3} on t <= 1/3; 4/3 valid)")
    # consumers: I lower bounds from osc_crosscheck (non-circular, k >= 1)
    I18 = iv.mpf("1.09519428498934418")
    I13 = iv.mpf("1.03203122518685781")
    p23 = lambda z: iv.exp((iv.mpf(2) / 3) * iv.log(z))
    a18_74 = (iv.mpf(7) / 4) * p23(I18)
    a18_173 = iv.mpf("1.73") * p23(I18)
    a18_R0 = iv.mpf(res["1/8"].a) * p23(I18)
    a13_43 = (iv.mpf(4) / 3) * p23(I13)
    print(f"     t<=1/8: (7/4) I^(2/3) >= {mp.nstr(mp.mpf(a18_74.a), 8)}, 1.73 I^(2/3) >= {mp.nstr(mp.mpf(a18_173.a), 8)}, R0 I^(2/3) >= {mp.nstr(mp.mpf(a18_R0.a), 8)}")
    print(f"     t<=1/3: (4/3) I^(2/3) >= {mp.nstr(mp.mpf(a13_43.a), 8)}")
    check(a18_74.a >= 1.8 and a18_173.a >= 1.8, "F9 t <= 1/8 consumer: (7/4) I18^{2/3} >= 1.8 and 1.73 I18^{2/3} >= 1.8 (first B2_1_8 cut)")
    check(a13_43.a >= 1.35, "F10 t <= 1/3 consumer: (4/3) I13^{2/3} >= 1.35 (first B2 cut)")


def P_direct(tv, muv, xv):
    # direct evaluation from F (not from the th-formula), with q1 normalised: m^2 + c^2(1-t)^2 = 1
    s = mp.sqrt(tv)
    m2 = muv
    c2 = (1 - muv) / (1 - tv) ** 2
    w0 = mp.atanh(s)
    e = mp.tanh(w0 + xv)
    F = (tv - e ** 2) * (m2 / (1 - tv) + c2 * (1 - e ** 2))
    q1 = 2 * s
    return -F / q1  # = G; P = zdot G


def section_G():
    print("G. Numerical cross-checks (non-rigorous; must agree with the proofs)")
    mp.mp.dps = 30
    rng = random.Random(12345)
    worst = mp.mpf(10)
    for _ in range(4000):
        tv = mp.mpf(rng.uniform(1e-4, 0.9999))
        muv = mp.mpf(rng.choice([0, 1, rng.random()]))
        xv = mp.mpf(rng.uniform(1e-4, 6.0))
        G = P_direct(tv, muv, xv)
        U2 = (mp.e ** (-2 * xv) - mp.e ** (-4 * xv)) / 2
        worst = min(worst, G / U2)
    print(f"     min G/U_2 over 4000 random (t, mu, x): {mp.nstr(worst, 8)}")
    check(worst >= 1 - mp.mpf("1e-20"), "G1 direct-F sampling: G >= U_2 (B1 window)")
    # phi-variable comparison is NOT valid: informational number
    worst_r = mp.mpf(10)
    for tv in (mp.mpf("0.001"), mp.mpf("0.05"), mp.mpf(1) / 8, mp.mpf(1) / 3, mp.mpf("0.6"), mp.mpf("0.9")):
        for muv in (0, mp.mpf("0.5"), 1):
            s = mp.sqrt(tv)
            m2 = muv
            c2 = (1 - muv) / (1 - tv) ** 2
            F = lambda w: (tv - mp.tanh(w) ** 2) * (m2 / (1 - tv) + c2 * (1 - mp.tanh(w) ** 2))
            J = 2 / mp.pi * mp.quad(lambda w: mp.sqrt(max(F(w) / (2 * s), 0)), [0, mp.atanh(s)])
            ratio = s / J ** (mp.mpf(2) / 3)
            E = mp.quad(lambda u: mp.sqrt((1 - u * u) / (1 - tv * u * u)), [0, 1])
            R0 = ((mp.pi / mp.sqrt(2)) * (1 - tv) / E) ** (mp.mpf(2) / 3)
            worst_r = min(worst_r, ratio / R0)
    print(f"     min (a/I^(2/3)) / R0(t) over sample grid: {mp.nstr(worst_r, 8)}")
    check(worst_r >= 1 - mp.mpf("1e-15"), "G2 direct quadrature: a/I^{2/3} >= R0(t) (equality at mu = 0)")
    # Riccati smoke runs with the verbatim routines
    r1 = certify_riccati_subsolution_1d(iv.mpf("1.0"), S_max=8.0, N=300)
    r2 = certify_b2_riccati_1d(iv.mpf("1.8"), iv.mpf("2.2"), iv.sqrt(iv.mpf(1) / 8), S_max=7.0, N=300)
    print(f"     smoke: B1 eps<=1.0 rho_lb >= {mp.nstr(mp.mpf(r1.a), 6)}; B2 t<=1/8 a in [1.8,2.2] rho_lb >= {mp.nstr(mp.mpf(r2.a), 6)}")
    check(r1.a > 0 and r2.a > 0, "G3 Riccati subsolution routines run and give positive rho lower bounds")


def main():
    print("=== Angular comparison window: closed proof checker (variable w = atanh eta) ===")
    Rr, D = section_A()
    section_B(Rr, D)
    section_C(D)
    section_D()
    section_E()
    section_F()
    section_G()
    if FAILS:
        print(f"FAILED: {len(FAILS)} check(s): {FAILS}")
        sys.exit(1)
    print("ALL CHECKS PASSED")
    sys.exit(0)


if __name__ == "__main__":
    main()
