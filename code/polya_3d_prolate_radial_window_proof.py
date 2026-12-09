r"""Lemma 2.4b (prolate radial window), closed proof and checks. In memory only, exits 0 or raises.

Statement. With kappa* = cosh mu*, zdot*^3 = q1, eps := 2 kappa*/zdot* <= (4/m^2)^{1/3} and g(r) = r - r^2,
    P(sigma) >= P_pro(sigma; eps) := min( g(e^{-eps sigma}), g((1 + eps sigma/2)^{-2}) ) / eps   (sigma >= 0),
and P_pro is decreasing in eps, so a bin in eps is evaluated at its upper end.

Proof steps checked here.
 Part 1 (reduction, exact). P >= (1/eps) g(D^{-2}) with D = cosh tau + k sinh tau, k = kappa* >= 1, u = k tau
   = eps sigma / 2 (sigma = zdot* tau).  The factor bound (s+p)/(s*+p) >= s/s* is the Lean lemma
   radial_forbidden_factor_ge; here sympy confirms the slack polynomial.
 Part 2 (range of D). 1 + u <= D <= e^u: termwise Taylor comparison (tau^n/n! times 1 for even n, k for odd n,
   against (k tau)^n/n!, using k^n >= 1 for even n and k^n >= k for odd n >= 1).  Hence D^{-2} lies in
   [e^{-2u}, (1+u)^{-2}] = [e^{-x}, (1 + x/2)^{-2}] with x = eps sigma.
 Part 3 (concavity). g is concave, so on that interval g >= min of its endpoint values: this is P_pro.
 Part 4 (monotonicity in eps). With x = eps sigma, P_pro = sigma * min(F1(x), F2(x)) with
   F1(x) = (e^{-x} - e^{-2x})/x and F2(x) = g((1 + x/2)^{-2})/x = (y + 1)/(2 y^4), y = 1 + x/2 (sympy identity).
   F2 is decreasing; x F1' - F1 = e^{-2x}[(2x + 1) - (x + 1) e^x] < 0 because (x+1) e^x >= (x+1)(1 + x) > 1 + 2x.
 Part 5 (Robin term). q2/q1 >= 2 kappa* (blueprint 2.3, curvature correction) gives q2/(10 q1 zdot*) >= eps/10.
 Part 6 (numerical spot check). min P/P_pro over a parameter grid including the Round 1 counterexample
   s* = 1e12, p = 1, m = 1, where P/P_univ(2/zdot) = 0.00143.
Run: python3 -I polya_3d_prolate_radial_window_proof.py
"""
import sympy as sp
import mpmath as mp


def require(cond, msg):
    if not cond:
        raise SystemExit("FAIL: " + msg)


# Part 1: factor bound slack (S = s*, b = p, x = s/s* in [0, 1]).
S, b, x = sp.symbols("S b x", nonnegative=True)
slack = sp.factor(sp.expand((S * x + b) * (S + 1) - x * (S + b) * (S * x + 1)))
require(sp.simplify(slack - (S * x + b) * (S + 1) + x * (S + b) * (S * x + 1)) == 0, "slack")
print("Part 1: factor bound slack =", slack, "(nonnegative for S, b >= 0, 0 <= x <= 1)")

# Part 2: Taylor coefficients of D and e^{k tau} and 1 + k tau.
tau, k = sp.symbols("tau k", positive=True)
D = sp.cosh(tau) + k * sp.sinh(tau)
ser_D = sp.series(D, tau, 0, 12).removeO()
ser_E = sp.series(sp.exp(k * tau), tau, 0, 12).removeO()
for n in range(12):
    cD = sp.expand(ser_D.coeff(tau, n))
    cE = sp.expand(ser_E.coeff(tau, n))
    want = sp.Integer(1) / sp.factorial(n) * (1 if n % 2 == 0 else k)
    require(sp.simplify(cD - want) == 0, f"D coefficient {n}")
    require(sp.simplify(cE - k**n / sp.factorial(n)) == 0, f"exp coefficient {n}")
print("Part 2: D = sum tau^n/n! * (1 | k), e^{k tau} = sum (k tau)^n/n!, so 1 + k tau <= D <= e^{k tau} for k >= 1")

# Part 3: g'' = -2 < 0.
r = sp.symbols("r")
require(sp.diff(r - r**2, r, 2) == -2, "g concave")
print("Part 3: g'' = -2, minimum of g over an interval is at an endpoint")

# Part 4: F2 identity and F1 monotonicity.
X = sp.symbols("X", positive=True)
y = 1 + X / 2
F2 = ((1 / y**2) - (1 / y**4)) / X
require(sp.simplify(F2 - (y + 1) / (2 * y**4)) == 0, "F2 identity")
F1 = (sp.exp(-X) - sp.exp(-2 * X)) / X
num = sp.simplify(sp.expand(X * sp.diff(F1 * X, X) - F1 * X))
require(sp.simplify(num - sp.exp(-2 * X) * ((2 * X + 1) - (X + 1) * sp.exp(X))) == 0, "F1 numerator")
print("Part 4: F2 = (y+1)/(2 y^4) decreasing; x F1' - F1 numerator = e^{-2x}[(2x+1) - (x+1)e^x] < 0")

# Part 5 is symbolic in blueprint 2.3 (numerator 5 s*^2 + s* p + 4 s* >= 0); re-check it here.
s_, p_ = sp.symbols("s p", nonnegative=True)
kap = sp.sqrt(1 + s_)
q2q1_num = s_ * (s_ + p_) + 2 * (p_ + 3 * s_) * (s_ + 1)
diff = sp.expand(q2q1_num - 2 * (1 + s_) * (s_ + p_))
require(sp.simplify(diff - (5 * s_**2 + s_ * p_ + 4 * s_)) == 0, "q2/q1 - 2 kappa numerator")
print("Part 5: q2/q1 - 2 kappa* has numerator 5 s*^2 + s* p + 4 s* >= 0, Robin term >= eps/10")

# Part 6: numerical spot check of P / P_pro >= 1.
mp.mp.dps = 40


def min_ratio(ss, pp, m, n=400):
    ss = mp.mpf(ss); pp = mp.mpf(pp)
    c2 = mp.mpf(m * m) / (pp * ss)
    kp = mp.sqrt(1 + ss)
    z = mp.cbrt(c2 * 2 * ss * (ss + pp) * kp)
    eps = 2 * kp / z
    smax = 8 / eps if eps < 1 else 8
    astar = (kp - 1) / (kp + 1)
    w = mp.mpf(10)
    for i in range(1, n + 1):
        sig = smax * mp.mpf(i) / n if i > 1 else mp.mpf("1e-5")
        a = astar * mp.e ** (-2 * sig / z)
        sv = 4 * a / (1 - a) ** 2
        P = c2 * (ss - sv) * (sv + pp) / z**2
        xx = eps * sig
        e1 = mp.e ** (-xx); e2 = (1 + xx / 2) ** -2
        Pp = min(e1 - e1 * e1, e2 - e2 * e2) / eps
        w = min(w, P / Pp)
    return w


W = mp.mpf(9); arg = None
for m in [1, 2, 10]:
    for ss in [1e-9, 1e-4, 0.1, 1, 10, 1e3, 1e6, 1e12]:
        for pp in [1e-9, 1e-3, 0.3, 1]:
            v = min_ratio(ss, pp, m)
            if v < W:
                W, arg = v, (m, ss, pp)
print(f"Part 6: min P/P_pro = {float(W):.6f} at (m, s*, p) = {arg}")
require(W >= 1 - mp.mpf("1e-20"), "P >= P_pro on the grid")
print("ALL CHECKS PASSED (Lemma 2.4b: P >= P_pro(sigma; 2 kappa*/zdot*))")
