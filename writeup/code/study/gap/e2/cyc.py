# Model B toy: window of L integers at x as Z/L, mu = prime indicator, data = Fourier coefficients |j| <= J.
# LP: min/max mu(c) s.t. mu >= 0 on the allowed support, data fixed. J* = smallest J certifying ALL points (width < 0.5).
import sys, numpy as np, sympy
from scipy.optimize import linprog
def run(x, L, zs):
    ns = np.arange(x, x+L); mu = np.array([1.0 if sympy.isprime(int(v)) else 0.0 for v in ns]); P = int(mu.sum())
    out = []
    for z in zs:
        M = int(np.prod([l for l in sympy.primerange(2, z+1)])) if z >= 2 else 1
        allowed = np.array([np.gcd(int(v), M) == 1 for v in ns]); idx = np.nonzero(allowed)[0]; n_al = len(idx)
        def ok(J):
            j = np.arange(0, J+1); E = np.exp(-2j*np.pi*np.outer(j, idx)/L)
            A = np.vstack([E.real, E.imag[1:]]); b = A @ mu[idx]
            for t in range(n_al):
                w = []
                for s in (1, -1):
                    c = np.zeros(n_al); c[t] = s
                    r = linprog(c, A_eq=A, b_eq=b, bounds=(0, None), method='highs'); w.append(s*r.fun)
                if w[1] - w[0] >= 0.5: return False
            return True
        lo, hi = 0, L//2
        while hi - lo > 1:
            mid = (lo+hi)//2
            if ok(mid): hi = mid
            else: lo = mid
        out.append((z, n_al, hi))
    return P, out
for x, L in ((10**6, 128), (10**6+1000, 128), (10**9, 128)):
    P, out = run(x, L, (1, 2, 3, 7))
    print('x', x, 'L', L, 'primes P', P, 'Nyquist L/2', L//2, '| (sieve level z, allowed sites, J*):', out, flush=True)
