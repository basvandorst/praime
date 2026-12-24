"""Brute-force check of sextic_hist_q.npz at small q: all monic sextics, squarefree by sympy, point counts over F_q and F_{q^2}
by direct enumeration of F_{q^2} = F_q[s]/(s^2 - nu).  Compares the weighted (a1, a2) histogram."""
import sys, itertools, numpy as np
from sympy import Poly, symbols, gcd, GF
D = '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/'
sys.path.insert(0, D)
from genus2_fast import chi_tab, nonresidue
X = symbols('x')
for q in [int(a) for a in sys.argv[1:]]:
    ch = chi_tab(q); nu = nonresidue(q)
    F2 = [(u, v) for u in range(q) for v in range(q)]
    def mul(a, b): return ((a[0] * b[0] + nu * a[1] * b[1]) % q, (a[0] * b[1] + a[1] * b[0]) % q)
    def ev(co, x):  # co = [c0..c5], monic sextic, x in F_{q^2}
        r = (1, 0)
        for k in (5, 4, 3, 2, 1, 0): r = mul(r, x); r = ((r[0] + co[k]) % q, r[1])
        return r
    hist = {}
    for co in itertools.product(range(q), repeat=6):
        P = Poly([1] + list(reversed(co)), X, modulus=q)
        if gcd(P, P.diff(X)).degree() != 0: continue
        n1 = 2 + sum(1 + ch[ev(co, (x, 0))[0]] for x in range(q))
        n2 = 2 + sum(1 + ch[(r[0] * r[0] - nu * r[1] * r[1]) % q] for r in (ev(co, x) for x in F2))
        a1 = n1 - q - 1; s2 = q * q + 1 - n2; a2 = (a1 * a1 - s2) // 2
        hist[(a1, a2)] = hist.get((a1, a2), 0) + 1
    z = np.load(D + 'sextic_hist_%d.npz' % q)
    h2 = {(int(x), int(y)): int(w) for x, y, w in zip(z['a1'], z['a2'], z['w'])}
    print('q = %d: brute bins %d total %d; fast bins %d total %d; equal: %s' % (q, len(hist), sum(hist.values()), len(h2), sum(h2.values()), hist == h2), flush=True)
    if hist != h2:
        for k in sorted(set(hist) | set(h2)):
            if hist.get(k) != h2.get(k): print('   ', k, 'brute', hist.get(k), 'fast', h2.get(k))
