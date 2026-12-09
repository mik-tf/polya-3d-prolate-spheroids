#!/usr/bin/env python3
"""
Region 4c tail proof: t1 >= 0 on [u_end, w*] for the oscillation certifier.

Setting (polya_3d_prolate_osc_cert.c, certify_angular_B1_osc, Region 4c):
  s0 = sqrt(t*), th = tanh u, D = 1 - s0*th,
  A = th (2 s0 - (1+t*) th) / D^2,   B = lam + (1-lam)(1-th^2)/D^2,   q = A*B,
  t* in [0.96, 1], lam in [0, 1], u in [u_end, w*] with u_end = 2, w* = atanh(s0)
  (w* = infinity when t* = 1).  u is measured from the turning point u = 0
  (q(0) = 0) and q increases up to the well centre th = s0.

Tail step: t1 = (5 q'^2 - 4 q q'') / (16 q^{5/2}) = d/du[-q'/(4 q^{3/2})] - q'^2/(16 q^{5/2}),
so  int_{u_end}^{w*} t1 <= q'(u_end)/(4 q(u_end)^{3/2}) - q'(w*)/(4 q(w*)^{3/2})
                       <= q'(u_end)/(4 q(u_end)^{3/2})        (since q' >= 0).
The certifier needs int (t1 - t2)_+ <= int t1, which holds when t1 >= 0 on [u_end, w*].
This script proves  F := 5 q'^2 - 4 q q'' >= 0  and q > 0 there, with exact rational arithmetic.

Method.  x = tanh u, d/du = (1 - x^2) d/dx.  With s = s0 (so t* = s^2):
  F = 4 (1-x^2) (1-sx)^2 * (-P) / (1-sx)^10,   P a polynomial in (x, s, lam)  (SymPy identity checked).
Domain: x in [tanh 2, s] subset [0.964, s],  s in [0.9797, 1]  (sqrt(0.96) > 0.9797, tanh 2 > 0.964).
Enlarged to b := 1-x in [0, 9/250], a := 1-s = alpha*b with alpha in [0,1] (x <= s), m := 1-lam in [0,1].
Exact: -P = b^3 * G(alpha,b,m),  G = m^2 R2 + m b R1 + b^2 R0  (polynomial identities checked).
Positivity of G >= 0 is certified by exact-rational adaptive interval bisection in three cases
  (ii) m = b*mu  (b >= m):          G = b^2 * (mu^2 R2 + mu R1 + R0)
  (i)  b = m*nu, m <= 9/250:        G = m^2 * (R2 + nu R1 + nu^2 R0)
  (iii) m >= 9/250 >= b:            G itself
each normalised polynomial strictly positive on its closed box.  Run with python3 -O.
"""
import sys
import random
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp


def require(cond, msg):
    if not cond:
        print("FAIL: " + msg)
        sys.exit(1)


x, s, l, al, b, m, mu, nu = sp.symbols("x s l alpha b m mu nu")

# ---------------------------------------------------------------- exact symbolic setup
D = 1 - s * x
A = x * (2 * s - (1 + s**2) * x) / D**2
B = l + (1 - l) * (1 - x**2) / D**2
q = A * B


def du(f):
    return (1 - x**2) * sp.diff(f, x)


qp = du(q)
qpp = du(qp)
F = sp.together(5 * qp**2 - 4 * q * qpp)
num, den = sp.fraction(F)
Pq = sp.cancel(num / (4 * (x - 1) * (x + 1) * (s * x - 1) ** 2))
Pq = sp.expand(Pq)
den_f = sp.factor(den)
require(sp.simplify(den_f - (s * x - 1) ** 10) == 0, "denominator is (s x - 1)^10")
require(sp.expand(num - 4 * (x - 1) * (x + 1) * (s * x - 1) ** 2 * Pq) == 0, "numerator factorisation")
print("PASS: F = 4 (1-x^2) (1-sx)^2 (-P) / (1-sx)^10 with P polynomial (deg %d), exact SymPy identity"
      % sp.Poly(Pq, x, s, l).total_degree())

# q' >= 0 structure: A' = 2 sig (1-x^2)/D^2, sig = (s-x)/D ; q' = A' (B + (1-l) A)
sig = (s - x) / D
Ap = du(A)
require(sp.simplify(Ap - 2 * sig * (1 - x**2) / D**2) == 0, "A' formula")
require(sp.simplify(qp - Ap * (B + (1 - l) * A)) == 0, "q' = A'(B + (1-lam) A)")
# 2s-(1+s^2)x = (1+s^2)(s-x) + s(1-s^2)
require(sp.expand(2 * s - (1 + s**2) * x - ((1 + s**2) * (s - x) + s * (1 - s**2))) == 0, "A numerator split")
print("PASS: q' = A'(B+(1-lam)A), A' = 2 sig (1-x^2)/D^2, sig=(s-x)/D >= 0 on x<=s (q' >= 0, q'=0 at x=s)")

# ---------------------------------------------------------------- change of variables
# x = 1-b, s = 1 - alpha b, lam = 1 - m
Qs = sp.expand((-Pq).subs({x: 1 - b, s: 1 - al * b, l: 1 - m}, simultaneous=True))
G = sp.cancel(Qs / b**3)
G = sp.expand(G)
require(sp.denom(sp.together(G)) == 1, "G is a polynomial")
require(sp.expand(Qs - b**3 * G) == 0, "-P = b^3 G exact")
Gm = sp.Poly(G, m)
require(Gm.degree() == 2, "G quadratic in m")
G0 = Gm.coeff_monomial(1)
G1 = Gm.coeff_monomial(m)
G2 = Gm.coeff_monomial(m**2)
R2 = G2
R1 = sp.cancel(G1 / b)
R0 = sp.cancel(G0 / b**2)
for R in (R2, R1, R0):
    require(sp.denom(sp.together(R)) == 1, "R_k polynomial")
R1 = sp.expand(R1)
R0 = sp.expand(R0)
require(sp.expand(G - (m**2 * R2 + m * b * R1 + b**2 * R0)) == 0, "G = m^2 R2 + m b R1 + b^2 R0 exact")
print("PASS: -P = b^3 (m^2 R2 + m b R1 + b^2 R0) exact; R2(b=0)=%s, R1(b=0)=%s" % (
    sp.factor(R2.subs(b, 0)), sp.factor(R1.subs(b, 0))))
print("      R0(b=0) =", sp.factor(R0.subs(b, 0)))

BMAX = Fr(9, 250)  # 1 - 0.964
Hii = sp.expand(mu**2 * R2 + mu * R1 + R0)                         # vars al,b,mu
Hi = sp.expand((R2 + nu * R1 + nu**2 * R0).subs(b, m * nu))        # vars al,m,nu  (b = m nu)
require(sp.expand(G.subs(m, b * mu) - b**2 * Hii) == 0, "case ii identity")
require(sp.expand(G.subs(b, m * nu) - m**2 * Hi) == 0, "case i identity")


# ---------------------------------------------------------------- exact rational interval positivity
def to_terms(expr, vars_):
    p = sp.Poly(expr, *vars_)
    return [(mo, Fr(int(co.p), int(co.q))) for mo, co in p.terms()]


def lower_bound(terms, lo, hi):
    """Exact lower bound of a polynomial with nonneg variable boxes [lo,hi] (all lo >= 0)."""
    total = Fr(0)
    for mo, co in terms:
        if co > 0:
            v = co
            for e, a_ in zip(mo, lo):
                if e:
                    v *= a_**e
        else:
            v = co
            for e, a_ in zip(mo, hi):
                if e:
                    v *= a_**e
        total += v
    return total


def certify(name, terms, box):
    """Adaptive bisection; returns (min leaf lower bound, number of leaves, max depth)."""
    stack = [(box, 0)]
    minlb = None
    leaves = 0
    maxd = 0
    while stack:
        (lo, hi), d = stack.pop()
        lb = lower_bound(terms, lo, hi)
        if lb > 0:
            leaves += 1
            maxd = max(maxd, d)
            minlb = lb if minlb is None or lb < minlb else minlb
            continue
        require(d < 60, "%s: bisection depth exceeded at box %s" % (name, (lo, hi)))
        w = [(h - l_) for l_, h in zip(lo, hi)]
        k = max(range(len(w)), key=lambda i: w[i])
        mid = (lo[k] + hi[k]) / 2
        h1 = list(hi)
        h1[k] = mid
        l2 = list(lo)
        l2[k] = mid
        stack.append(((tuple(lo), tuple(h1)), d + 1))
        stack.append(((tuple(l2), tuple(hi)), d + 1))
    return minlb, leaves, maxd


Z, O = Fr(0), Fr(1)
results = {}
# case ii: vars (al, b, mu)
t_ii = to_terms(Hii, (al, b, mu))
results["ii"] = certify("case ii", t_ii, ((Z, Z, Z), (O, BMAX, O)))
# case i: vars (al, m, nu)
t_i = to_terms(Hi, (al, m, nu))
results["i"] = certify("case i", t_i, ((Z, Z, Z), (O, BMAX, O)))
# case iii: vars (al, b, m), m in [9/250, 1]
t_iii = to_terms(G, (al, b, m))
results["iii"] = certify("case iii", t_iii, ((Z, Z, BMAX), (O, BMAX, O)))
for k, (mn, nl, md) in results.items():
    require(mn > 0, "case %s min lower bound positive" % k)
    print("PASS: case (%s): normalised polynomial > 0 on whole box; min leaf lower bound = %.6e, leaves = %d, max depth = %d"
          % (k, float(mn), nl, md))

# domain facts (exact rationals)
e_lo = Fr(2718281828, 10**9)  # e > 2.718281828
require(e_lo < Fr(2718281829, 10**9), "e lower bound sanity")
e4 = e_lo**4
require((e4 - 1) / (e4 + 1) >= Fr(964, 1000), "tanh 2 >= 0.964  (e^4 > 54.59)")
require(Fr(9797, 10000) ** 2 < Fr(96, 100), "0.9797^2 < 0.96 so s0 >= 0.9797 on t* >= 0.96")
require(Fr(9797, 10000) >= Fr(964, 1000), "s0 lower bound >= x lower bound (domain nonempty)")
print("PASS: tanh 2 >= 0.964, s0 = sqrt(t*) >= 0.9797 (exact rational), so [tanh 2, s0] lies in the certified box")

# ---------------------------------------------------------------- q > 0 on the domain
# A = x((1+s^2)(s-x) + s(1-s^2)) / D^2, with x in (0,1), x <= s <= 1, D = 1 - s x > 0.
# If s < 1: s(1-s^2) > 0.  If s = 1: (1+s^2)(s-x) = 2(1-x) > 0 (finite u gives x < 1).  So A > 0.
# B >= (1-lam)(1-x^2)/D^2 + lam > 0 (lam in [0,1], 1 - x^2 > 0).  Hence q = A B > 0.
# Value check: q at x=s: q(s) = s^2/(1-s^2)*B(s) > 0 for s<1.
require(sp.simplify(A.subs(x, s) - s**2 / (1 - s**2)) == 0, "A at centre = s^2/(1-s^2)")
print("PASS: q > 0 for x in [0.964,s], x<1 (A>0 by split (1+s^2)(s-x)+s(1-s^2), B>0); q(w*) finite positive for s<1, q->inf (q'/q^{3/2}->0) for s=1")

# ---------------------------------------------------------------- numeric cross-check of derivation (not part of the proof)
mp.mp.dps = 40
random.seed(12345)


def q_num(u, sv, lv):
    th = mp.tanh(u)
    Dn = 1 - sv * th
    return th * (2 * sv - (1 + sv**2) * th) / Dn**2 * (lv + (1 - lv) * (1 - th**2) / Dn**2)


worst_rel = mp.mpf(0)
minF = None
for _ in range(60):
    sv = mp.mpf(random.uniform(0.9797, 0.9999999))
    lv = mp.mpf(random.choice([0, 1, random.random()]))
    wst = mp.atanh(sv)
    uu = 2 + (wst - 2) * mp.mpf(random.random()) if wst > 2 else mp.mpf(2)
    f = lambda t: q_num(t, sv, lv)
    q0, q1, q2 = f(uu), mp.diff(f, uu), mp.diff(f, uu, 2)
    Fn = 5 * q1**2 - 4 * q0 * q2
    xv = mp.tanh(uu)
    bv = 1 - xv
    # symbolic prediction
    Fs = sp.lambdify((x, s, l), F, "mpmath")(xv, sv, lv)
    rel = abs(Fn - Fs) / (abs(Fs) + mp.mpf(10) ** -30)
    worst_rel = max(worst_rel, rel)
    require(Fn >= 0, "numeric F >= 0 at sample")
    minF = Fn if minF is None or Fn < minF else minF
require(worst_rel < mp.mpf(10) ** -15, "symbolic F matches numeric differentiation")
print("PASS: numeric cross-check (mpmath, 60 samples): symbolic F matches finite-difference F, max rel diff %s; min sampled F = %s"
      % (mp.nstr(worst_rel, 3), mp.nstr(minF, 5)))

print("PASS: t1 = F/(16 q^{5/2}) >= 0 on [u_end=2, w*] for all t* in [0.96,1], lam in [0,1]; hence (t1 - t2)_+ <= t1 and the tail bound q'(u_end)/(4 pi q(u_end)^{3/2}) is valid.")
sys.exit(0)
