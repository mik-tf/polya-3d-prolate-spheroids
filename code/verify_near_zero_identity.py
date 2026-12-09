#!/usr/bin/env python3
"""
SymPy check of the closed-form near-zero identity used by near_zero_N_t2_sub() in
polya_3d_prolate_osc_cert.c (read-only; the C file is never modified here).

Setting.  Near t = 0 the Airy-Prufer integrand numerator is, with Q = q1 t f(t),
f(t) = 1 + a1 t + t^2 K(t), Phi = (2/3) sqrt(q1) t^{3/2} g(t), g = 1 + (3 a1/10) t + m t^2:
    N(t) = g^2 [ 5 (f + t f')^2 - 4 t f (2 f' + t f'') ] - 5 f^3 = t^2 * N_t2(t),
so that the integrand is N_t2 / (16 sqrt(q1) f^{5/2} g^2 t^{1/2}).
K, K', K'' are the symbols k, kp, kpp (independent of t); m, a1 are symbols.

Checks (each must have simplify(diff) == 0):
  c0   : C code c0 equals N_t2 at t = 0 (computed from the definition).
  E2   : C code E2 (with E2_t) equals (E - 5 - 12 a1 t)/t^2, E = 5 (f+tf')^2 - 4 t f (2f'+tf'').
  G2   : C code G2 (with G2_t) equals (g^2 - 1 - (3 a1/5) t)/t^2.
  F2   : C code F2_t equals the t^3 coefficient of f^3 (f^3 = 1 + 3 a1 t + (3 a1^2 + 3 k) t^2 + F2_t t^3).
  lin  : C code lin equals the (exact) t-linear remainder: N_t2 - c0 - t^2 G2 E2 divided by t.
  total: c0 + t lin + t^2 G2 E2 equals N_t2 identically.
Exit 0 only if every check passes. Uses no assert (works under python3 -O).
"""
import sys
import sympy as sp

t, a1, k, kp, kpp, m = sp.symbols("t a1 k kp kpp m")


def main() -> int:
    # ---- definition, from the integrand ----
    Kf = sp.Function("K")
    f_fun = 1 + a1 * t + t ** 2 * Kf(t)
    f1_fun = sp.diff(f_fun, t)
    f2_fun = sp.diff(f_fun, t, 2)
    sub = {sp.Derivative(Kf(t), (t, 2)): kpp, sp.Derivative(Kf(t), t): kp}
    f = 1 + a1 * t + t ** 2 * k
    f1 = f1_fun.subs(sub).subs(Kf(t), k)
    f2 = f2_fun.subs(sub).subs(Kf(t), k)
    g = 1 + sp.Rational(3, 10) * a1 * t + m * t ** 2
    E = 5 * (f + t * f1) ** 2 - 4 * t * f * (2 * f1 + t * f2)
    N = g ** 2 * E - 5 * f ** 3
    N_t2_def = sp.cancel(sp.expand(N) / t ** 2)

    # ---- transcription of near_zero_N_t2_sub (lines ~200 to 300 of the C file) ----
    R = sp.Rational
    a1_2 = a1 ** 2
    mm = m  # in C: m is the t^2 coefficient of g (r_sq-based interval), here the symbol m
    dm = (mm - R(3, 14) * k) + R(3, 56) * a1_2
    c0 = (R(144, 35) * a1_2 - R(48, 7) * k) + 10 * dm
    p1 = 2 * k + t * kp
    p2 = 2 * k + 4 * t * kp + t ** 2 * kpp
    A2 = k + p1
    B1 = 2 * p1 + p2
    E2_t = 10 * kp - 4 * (6 * kp + t * kpp)
    E2_t = E2_t + 20 * a1 * A2
    E2_t = E2_t + 5 * t * A2 ** 2
    E2_t = E2_t - 4 * (a1 * B1 + (2 * a1 * k + t * k * B1))
    G2_t = R(3, 5) * a1 * mm + t * mm ** 2
    k2 = k ** 2
    F2_t = a1_2 * a1 + 6 * a1 * k
    F2_t = F2_t + t * (3 * a1_2 * k + 3 * k2)
    F2_t = F2_t + t ** 2 * (3 * a1 * k2)
    F2_t = F2_t + t ** 3 * (k2 * k)
    E2 = 12 * a1_2 + 6 * k + t * E2_t
    G2 = R(9, 100) * a1_2 + 2 * mm + t * G2_t
    lin = E2_t + (5 * G2_t - 5 * F2_t)
    lin = lin + (R(3, 5) * a1 * E2 + 12 * a1 * G2)
    N_t2_code = c0 + t * lin + t ** 2 * (G2 * E2)

    results = []

    def check(name, lhs, rhs):
        ok = sp.simplify(sp.expand(lhs - rhs)) == 0
        results.append((name, ok))
        print(f"  {name:6s}: {'MATCH' if ok else 'MISMATCH'}")
        if not ok:
            print(f"     diff = {sp.factor(sp.simplify(sp.expand(lhs - rhs)))}")

    print("=== near_zero_N_t2_sub closed-form identity (SymPy) ===")
    check("c0", c0, N_t2_def.subs(t, 0))
    check("E2", E2, sp.cancel(sp.expand(E - 5 - 12 * a1 * t) / t ** 2))
    check("G2", G2, sp.cancel(sp.expand(g ** 2 - 1 - R(3, 5) * a1 * t) / t ** 2))
    check("F2", F2_t, sp.cancel(sp.expand(f ** 3 - 1 - 3 * a1 * t - (3 * a1_2 + 3 * k) * t ** 2) / t ** 3))
    lin_def = sp.cancel(sp.expand(N_t2_def - c0 - t ** 2 * G2 * E2) / t)
    check("lin", lin, lin_def)
    check("total", N_t2_code, N_t2_def)

    bad = [n for n, ok in results if not ok]
    if bad:
        print(f"FAIL: mismatch in {bad}")
        return 1
    print("ALL MATCH: exit 0")
    return 0


if __name__ == "__main__":
    sys.exit(main())
