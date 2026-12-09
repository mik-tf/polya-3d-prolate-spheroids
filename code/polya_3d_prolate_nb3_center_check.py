# NB3: check beta = zeta''/(2 zeta'^2) = -1/(4 zeta0) at phi=0 for the angular Langer map,
# and that beta - M'/M < 0 (Neumann phase > pi/2) for sample (m, c, E).
from mpmath import mp, mpf, sin, cos, sqrt, quad, findroot, airyai, airybi, diff, pi
mp.dps = 30
def run(m, c, E):
    M2 = mpf(m)**2 - mpf(1)/4
    V = lambda p: c**2*sin(p)**2 + M2/cos(p)**2
    ps = findroot(lambda p: V(p) - E, (mpf('1e-6'), pi/2 - mpf('1e-6')), solver='bisect')
    zeta = lambda p: (mpf(3)/2*quad(lambda t: sqrt(max(E - V(t), 0)), [p, ps]))**(mpf(2)/3)
    z0 = zeta(0); d1 = diff(zeta, 0); d2 = diff(zeta, 0, 2)
    beta = d2/(2*d1**2)
    Mf = lambda x: sqrt(airyai(-x)**2 + airybi(-x)**2)
    rhs = beta - diff(Mf, z0)/Mf(z0)
    return z0, beta, -1/(4*z0), rhs
for (m, c, E) in [(4, 3, 30), (4, 10, 60), (10, 40, 200), (6, 0.5, 60), (20, 80, 700)]:
    z0, b, ref, rhs = run(m, mpf(c), mpf(E))
    print(m, c, E, 'z0=%.6f beta=%.10f -1/(4z0)=%.10f  beta-M\'/M=%.6e' % (z0, b, ref, rhs))
