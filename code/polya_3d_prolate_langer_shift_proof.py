#!/usr/bin/env python3
r"""HISTORICAL (Round 3 referee M1): phi = arcsin(eta) diagnostic, not load-bearing. Theorem B is stated
once, in w = artanh(eta), with the classical action I_cl(Lam) = I(Lam; m^2); in phi the B1 curvature
claims fail for t* > 1/2, so this phi-variable check is kept only as a record.
The 1/(4m) Langer-shift charge it bounds is kept in the certificate as a conservative, unnecessary
margin (classical action already in w); this script stays in the strict runner as a supporting check.

Lemma 4.2 (Langer shift) check.  In memory only, writes nothing, exit 0 on PASS.

Proof is analytic (scratch/langer_shift_lemma.md).  This script:
 (A) RIGOROUS (mpmath iv): Step 5, m*B(m) < 1/4 for all m >= 1, via
     (A1) the coefficient bound 32*(1/56 + 3/256) < 1 (covers all x = 1/m in (0,1] analytically), and
     (A2) a redundant direct iv enclosure of m*B(m) on subintervals of x in [2^-30, 1].
 (B) SANITY (floating): the elementary integral J(a) = pi/sqrt(1+a^2);
     the pointwise bounds P <= 1/(2 sqrt h), Q <= 1/(2 kappa) of Step 2 on random (E, M^2, c);
     D <= B(m) <= 1/(4m) at the true eigenvalues Lambda_{m,l}(c) on a grid.
"""
import sys
sys.dont_write_bytecode = True
import numpy as np
from mpmath import iv, mp
from scipy.integrate import quad
from scipy.optimize import brentq

FAIL = []


def check(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        FAIL.append(msg)


# ---------- (A) rigorous ----------
iv.dps = 40
coef = iv.mpf(32) * (iv.mpf(1) / 56 + iv.mpf(3) / 256)
check(coef.b < 1 and (iv.mpf(1) / 56 + iv.mpf(3) / 256).b < iv.mpf('0.0296').a,
      f"A1: 1/56+3/256 < 0.0296 and 32*(1/56+3/256) = {coef} < 1")


def mB_iv(x):
    # m*B(m) with x = 1/m
    return 1 / (4 * (1 + iv.sqrt(1 - x * x / 4))) + 1 / (8 * iv.sqrt(1 + x / 2))


ok = True
lo = iv.mpf(2) ** -30
edges = [lo]
while edges[-1].a < 1:
    edges.append(min(edges[-1] * iv.mpf('1.01'), iv.mpf(1)))
for a, b in zip(edges[:-1], edges[1:]):
    X = iv.mpf([a.a, b.b])
    # monotone pieces: first term increasing in x, second decreasing in x -> bound sum by endpoint values
    up = 1 / (4 * (1 + iv.sqrt(1 - X.b * X.b / 4))) + 1 / (8 * iv.sqrt(1 + iv.mpf(X.a) / 2))
    if not up.b < iv.mpf(1) / 4:
        ok = False
        print("  A2 fails on", X)
        break
check(ok, f"A2: m*B(m) < 1/4 on {len(edges)-1} iv cells covering x=1/m in [2^-30,1]")
check(mB_iv(iv.mpf(1)).b < iv.mpf('0.2361'), f"A2: B(1) = {mB_iv(iv.mpf(1))} < 0.2361")

# ---------- (B) sanity ----------
mp.dps = 30
errJ = max(abs(mp.quad(lambda th: 1 / (1 + (a * mp.sin(th)) ** 2), mp.linspace(-mp.pi / 2, mp.pi / 2, 41))
               - mp.pi / mp.sqrt(1 + a * a)) for a in [mp.mpf('0.1'), 1, 3, 17])
check(errJ < 1e-25, f"B1: J(a) = pi/sqrt(1+a^2), max err {float(errJ):.1e}")


def PQ(E, M2, c):
    g = lambda u: M2 * u + c * c * u / (1 + u)
    us = brentq(lambda u: g(u) - (E - M2), 0, (E - M2) / M2 + 1)
    a = np.sqrt(us)
    # t = a sin(th) removes the endpoint singularity: dt/sqrt(g(a^2)-g(t^2))
    f = lambda th, w: (a * np.cos(th)) / np.sqrt(max(g(us) - g((a * np.sin(th)) ** 2), 1e-300)) * w(a * np.sin(th))
    P = quad(lambda th: f(th, lambda t: 1 / (1 + t * t)), -np.pi / 2, np.pi / 2, limit=200)[0] / (2 * np.pi)
    Q = quad(lambda th: f(th, lambda t: 1.0), -np.pi / 2, np.pi / 2, limit=200)[0] / (2 * np.pi)
    kap = np.sqrt(M2 + c * c / (1 + us) ** 2)
    h = (1 + us) * M2 + c * c / (1 + us)
    return P, Q, 1 / (2 * np.sqrt(h)), 1 / (2 * kap)


rng = np.random.default_rng(1)
okP = okQ = True
for _ in range(300):
    M2 = rng.uniform(0.7, 400)
    E = M2 + rng.uniform(0.01, 2000)
    c = rng.uniform(0, 60)
    P, Q, bP, bQ = PQ(E, M2, c)
    okP &= P <= bP * (1 + 1e-7)
    okQ &= Q <= bQ * (1 + 1e-7)
check(okP and okQ, "B2: Step 2 bounds P <= 1/(2 sqrt h), Q <= 1/(2 kappa) on 300 random (E, M^2, c)")


def eigs(m, c):
    N = int(100 + 3 * c)
    n = m + np.arange(N)
    al = np.sqrt(((n[:-1] + 1) ** 2 - m * m) / (4.0 * (n[:-1] + 1) ** 2 - 1))
    eta = np.diag(al, 1) + np.diag(al, -1)
    return np.linalg.eigvalsh(np.diag(n * (n + 1.0)) + c * c * (eta @ eta))


def action(E, M2, c):
    f = lambda p: E - c * c * np.sin(p) ** 2 - M2 / np.cos(p) ** 2
    if f(0.0) <= 0:
        return 0.0
    pm = brentq(f, 0.0, np.pi / 2 - 1e-12)
    return 2 * quad(lambda p: np.sqrt(max(f(p), 0.0)), 0, pm, limit=400)[0] / np.pi


B = lambda m: (m - np.sqrt(m * m - .25)) + 1 / (8 * np.sqrt(m * m + m / 2))
worst, arg, okfloor = 0.0, None, True
for c in [0, 0.3, 1, 2, 5, 10, 20, 40]:
    for m in [1, 2, 3, 5, 10, 20]:
        ev = eigs(m, c)
        for l in [0, 1, 3, 10, 40]:
            lam = ev[l]
            okfloor &= lam >= m * (m + 1) - 1e-9
            d = action(lam + .25, m * m - .25, c) - action(lam, m * m, c)
            if d < -1e-9:
                worst = 9.0
            r = d / B(m)
            if r > worst:
                worst, arg = r, (c, m, l, d)
check(okfloor, "B3: Lambda_{m,l}(c) >= m(m+1) on grid (Step 0)")
check(0 <= worst <= 1.0, f"B3: 0 <= D <= B(m) at eigenvalues, max D/B = {worst:.4f} at (c,m,l,D)={arg}")
check(all(B(m) * m < .25 for m in range(1, 2000)), "B3: B(m) < 1/(4m), m = 1..1999 (float)")

print("RESULT:", "PASS" if not FAIL else f"FAIL ({len(FAIL)})")
sys.exit(0 if not FAIL else 1)
