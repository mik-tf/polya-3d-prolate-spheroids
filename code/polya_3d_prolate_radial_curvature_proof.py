#!/usr/bin/env python3
"""
Exact symbolic proof of the Robin curvature inequality q2/q1 >= 2 kappa* (radial prolate).

Q = c2 (s - S)(s + p), d/dy = 2 s sqrt(1+s) d/ds, q1 = Q_y(S), q2 = Q_yy(S), kappa* = sqrt(1+S).
Claims (S > 0, p > 0):
  q2/q1 = [S(S+p) + 2(p+3S)(S+1)] / ((S+p) sqrt(1+S))
  (q2/q1 - 2 kappa*) (S+p) kappa* = 5 S^2 + S p + 4 S   (matches radial_window_proof.py Part 5 numerator)
  hence q2/q1 >= 2 kappa*.
Exit 0 on success; uses require() (survives python3 -O).
Run: python3 -I polya_3d_prolate_radial_curvature_proof.py
"""
import sys
import sympy as sp


def require(cond, msg):
    if not cond:
        sys.stderr.write("FAIL: " + msg + "\n")
        sys.exit(1)


s, S, p, c2 = sp.symbols("s S p c2", positive=True)
Q = c2 * (s - S) * (s + p)
D = lambda f: 2 * s * sp.sqrt(1 + s) * sp.diff(f, s)
q1 = sp.simplify(D(Q).subs(s, S))
q2 = sp.simplify(D(D(Q)).subs(s, S))
require(sp.simplify(q1 - 2 * c2 * S * (S + p) * sp.sqrt(1 + S)) == 0, "q1 = 2 c2 S (S+p) kappa*")

target = (S * (S + p) + 2 * (p + 3 * S) * (S + 1)) / ((S + p) * sp.sqrt(1 + S))
require(sp.simplify(q2 / q1 - target) == 0, "q2/q1 closed form")
print("q2/q1 = [S(S+p) + 2(p+3S)(S+1)] / ((S+p) sqrt(1+S)): zero remainder")

k = sp.sqrt(1 + S)
num = sp.simplify((q2 / q1 - 2 * k) * (S + p) * k)
require(sp.simplify(num - (5 * S**2 + S * p + 4 * S)) == 0, "numerator 5S^2 + S p + 4S")
print("(q2/q1 - 2 kappa*)(S+p) kappa* = 5 S^2 + S p + 4 S: zero remainder (same as radial_window_proof Part 5)")

# positivity: positive symbols make every monomial positive; denominator (S+p) kappa* > 0
require(sp.simplify(5 * S**2 + S * p + 4 * S - S * (5 * S + p + 4)) == 0, "factored form S(5S + p + 4)")
require((5 * S + p + 4).is_positive and S.is_positive and ((S + p) * k).is_positive, "sign of factors")
print("hence q2/q1 - 2 kappa* = S(5S+p+4)/((S+p) kappa*) > 0 for S, p > 0, i.e. q2/q1 > 2 kappa*")
print("PASS radial_curvature_proof")
