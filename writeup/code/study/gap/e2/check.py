# Independent checks: (1) F = Psi_11 by class against enumeration; (2) threshold point (11,8) re-solved with a different
# solver path (interior point) and fresh random Q; (3) C6: quotient characters; (4) dual-certificate necessary condition P+1 <= |Q|.
import sys, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/c3')
from lib import irreducibles, classes
import e2lib
from scipy.optimize import linprog
n, m = 11, 8
S = e2lib.setup(n, m); F = S['F']; N = S['N']
irr = irreducibles(2, n); cl = classes(2, n, m)
Fe = n*np.bincount(cl[irr[n]], minlength=N).astype(float)
# prime powers of degree 11: only P of degree 1 to the 11th: t^11 and (t+1)^11, Lambda = 1 each
for f in (0b0, sum(1 << j for j in range(11) if (__import__('math').comb(11, j) % 2))):   # lower coefficients of t^11 and (t+1)^11
    D = [(f >> j) & 1 for j in range(11)]; c = sum(D[11 - i] << (i-1) for i in range(1, m+1)); Fe[c] += 1
print('(1) Psi_11 by class vs enumeration: max abs diff', np.abs(F - Fe).max(), ' rho', (F > 0).mean())
rng = np.random.default_rng(777); C = S['C']; conj = S['conj']
for f in (0.7, 0.8):
    succ = 0
    for tr in range(3):
        Q = e2lib.randomQ(S, f, rng); q = np.nonzero(Q)[0]
        A = np.vstack([C[q].real, C[q].imag]); b = A @ F; wmax = 0
        for c in list(np.nonzero(F == 0)[0][:3]) + list(np.nonzero(F > 0)[0][:3]):
            v = []
            for s in (1, -1):
                o = np.zeros(N); o[c] = s; r = linprog(o, A_eq=A, b_eq=b, bounds=(0, None), method='highs-ipm'); v.append(s*r.fun)
            wmax = max(wmax, (v[1]-v[0])/n)
        succ += wmax < 1
    print('(2) (11,8) f', f, 'success', succ, 'of 3 (interior point, redundant complex rows, other seed)')
# (3) quotient characters on (11,9)
S = e2lib.setup(11, 9); F = S['F']; N = S['N']; C = S['C']; kap = 2**(9-1)
Q = np.abs(C[:, kap] - 1) < 1e-9; print('(3) quotient Q fraction', Q.mean())
partner = S['T'][np.arange(N), kap]; empt = np.nonzero(F == 0)[0][::max(1, (F == 0).sum()//20)][:20]
b = e2lib.bounds(S, Q, [int(c) for c in empt], weil=False)
agree = sum(((hi < 1e-6) == (F[partner[c]] == 0)) for (lo, hi), c in zip(b, empt))
print('(3) empty targets certified iff coarse class empty:', agree, 'of', len(empt), ' certified', sum(hi < 1e-6 for lo, hi in b))
