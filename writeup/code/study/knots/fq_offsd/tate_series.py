# Smooth (Tate) part of the off-diagonal self-dual values as rational functions of q and series in 1/q.
import sys, functools, json
import sympy as sp
from fractions import Fraction
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W
W.branching = functools.lru_cache(maxsize=None)(W.branching)
import h7_closed as H
import predict2 as P   # reuses decs, petersen, A11 etc. (its import prints the validation again)
# zero all cusp traces: level 1/2 forms, Siegel s[5,1] forms, T_{q^2} traces
W.tnew = lambda k, lev, q: 0; W.tsign = lambda k, sgn, q: 0
W.S1 = lambda k, q: -q - 1 if k == 2 else 0; W.SG02_full = lambda k, q: -q if k == 2 else 0
H.SIEG = lambda j, k, q: 0
P.S1 = lambda k, q: -q - 1 if k == 2 else 0
P.P2 = lambda k, q: 0
Q, x = sp.symbols('q x')
qs = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73]
for (n, n2) in [(3, 7), (5, 7)]:
    d = (n + n2) // 2
    vals = []
    for q in qs:
        E = P.E5 if d == 5 else P.E6
        tot = 0
        for (k, l), sgn in [((1, 1), 1), ((1, n), -1), ((1, n2), -1), ((n, n2), 1)]:
            for lam, m in P.decs[(min(k, l), max(k, l))].items():
                e = (k + l - sum(lam)) // 2; tot += sgn * m * q**e * E(*lam, q)
        vals.append((q, sp.Rational(tot, n * n2)))
    poly = sp.expand(sp.interpolate(vals[:16], Q)); ok = all(poly.subs(Q, q) == v for q, v in vals[16:])
    kuT = sp.cancel(poly * Q**((n + n2) // 2) / ((Q - 1) * Q**(d - 1) * (Q**n - Q) / n * (Q**n2 - Q) / n2))
    print('Pi(%d,%d;%d)_Tate = %s   held-out %s' % (n, n2, d, sp.factor(poly), ok))
    print('   ku_Tate = %s' % sp.factor(kuT))
    print('   ku_Tate series in x = 1/q: %s' % sp.series(kuT.subs(Q, 1 / x), x, 0, 8).removeO())
