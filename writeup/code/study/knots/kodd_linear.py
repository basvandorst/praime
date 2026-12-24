# Large-J instability of the direct odd kernel: the J-linear term J (1 - 1/p0) ghat(0)/2 * sum_{a<=A,(a,p0)=1} mu(a)/a does not vanish at finite A.
# Compute the Mertens residual R_A, ghat(0) = int Phi_s(y^2) dy, the spurious term, and the kernel for A = 201, 401, 1001 at J = 2, 5, 8, 12 (p0 = 3 and pairs).
import math, numpy as np; from sympy import mobius
from kern_direct import phis, F0
Y = np.linspace(0, 6, 60001); dY = Y[1] - Y[0]; g0 = 2 * dY * phis(Y * Y).sum()      # ghat(0) = int_{-inf}^{inf} g = 2 int_0^inf Phi_s(y^2) dy
print('ghat(0) = int g = %.5f' % g0)
def kodd_A(J, S, A):
    tot = 0.0; RA = 0.0
    for a in range(1, A + 1, 2):
        mu = int(mobius(a))
        if mu == 0 or any(a % s == 0 for s in S): continue
        RA += mu / a
        jmax = int(3 * a * J) + 2; j = np.arange(1, jmax + 1)
        for s in S: j = j[j % s != 0]
        tot += mu / a**2 * phis(j * j / (a * a * J * J)).sum()
    return -math.pi**2 / (4 * F0) * tot, RA
for S, name in (((), 'pairs'), ((3,), 'p0=3'), ((5,), 'p0=5')):
    fac = 1.0
    for s in S: fac *= (1 - 1 / s)
    for A in (201, 401, 1001, 2001):
        row = []
        for J in (2.0, 5.0, 8.0, 12.0):
            k, RA = kodd_A(J, S, A); spur = -math.pi**2 / (4 * F0) * J * fac * g0 / 2 * RA
            row.append('J=%g: K %+.3f (R_A %+.4f, spurious %+.3f, corrected %+.3f)' % (J, k, RA, spur, k - spur))
        print('%s A = %d: ' % (name, A) + ' | '.join(row), flush=True)
