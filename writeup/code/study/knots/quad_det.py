# Deterministic quadruple term with the full coprimality restriction, class c, P = 1999, u = 1.6:
#   Q_det(c) = - sum_{distinct quadruples D = p1 p2 p3 p4} D^{-1/2} sum_{d | D} mu(d) [K_even(J/d) + s_c K_odd(J/d)],  J = sqrt(D/M),
# for the three types 31 (A,A,A,B: D = 3 mod 4, mixed kernels Km/Ko), 13 (A,B,B,B: mixed), 22 (A,A,B,B: D = 1 mod 4, Ks/Ko4);
# a-restriction neglected (all primes >= 3; only p = 3 matters a little).  Compare with the raw Q31, Q13, Q22 and with the cumulants kappa = Q - Wick.
#   exact (ab_quad_P2000_u16.log): class 1: Q31 3281.8 (kappa31 2128), Q13 3752.3 (2416), Q22 1137.1 (-455); class 3: Q31 254.6 (201), Q13 488.5 (430), Q22 1580.8 (1234).
import sys, math, itertools, numpy as np; from kern_m import build; from kern_direct import build_odd
from sympy import primerange
P0 = int(sys.argv[1]) if len(sys.argv) > 1 else 2000; u = float(sys.argv[2]) if len(sys.argv) > 2 else 1.6
Q = np.array(list(primerange(3, P0 + 1)), float); P = Q[-1]; M = P ** u
A = Q[Q % 4 == 1]; B = Q[Q % 4 == 3]
K = build(4); KO = build_odd(())
def kev_same(J): return K['Ks'](J)
def kev_mix(J): return K['Km'](J)
def kod_same(J): return KO['Ko4'](J)
def kod_mix(J): return KO['Ko'](J)
def quad_sum(T1, T2, n1, n2):
    """sum over n1 distinct from T1 and n2 distinct from T2 of D^{-1/2} sum_{d|D} mu(d) [ke(J/d), ko(J/d)]; returns (even, odd) sums."""
    same = ((n2 % 2) == 0)   # number of 3-mod-4 primes even -> D = 1 mod 4
    ke = kev_same if same else kev_mix; ko = kod_same if same else kod_mix
    ev = 0.0; od = 0.0
    c1 = list(itertools.combinations(range(len(T1)), n1)); c2 = list(itertools.combinations(range(len(T2)), n2))
    P1 = np.array([[T1[i] for i in c] for c in c1]) if n1 else np.zeros((1, 0)); P2 = np.array([[T2[i] for i in c] for c in c2]) if n2 else np.zeros((1, 0))
    CH = max(1, 3_000_000 // max(1, len(P2)))
    for s in range(0, len(P1), CH):
        p1 = P1[s:s + CH]                                     # (m1, n1)
        primes = np.concatenate([np.repeat(p1[:, None, :], len(P2), axis=1), np.repeat(P2[None, :, :], len(p1), axis=0)], axis=2).reshape(-1, n1 + n2)   # (m1*m2, 4)
        D = primes.prod(axis=1); J = np.sqrt(D / M); wgt = D ** -0.5
        e = np.zeros(len(D)); o = np.zeros(len(D))
        for r in range(0, 5):
            for idx in itertools.combinations(range(4), r):
                d = primes[:, list(idx)].prod(axis=1) if r else np.ones(len(D)); mu = (-1) ** r
                Jd = J / d; e += mu * ke(Jd); o += mu * ko(Jd)
        ev += (wgt * e).sum(); od += (wgt * o).sum()
    return -ev, -od
print('P = %d, u = %.2f, |A| = %d, |B| = %d, M = %.0f' % (P, u, len(A), len(B), M), flush=True)
for name, n1, n2 in [t for t in (('31', 3, 1), ('13', 1, 3), ('22', 2, 2)) if t[0] in (sys.argv[3] if len(sys.argv) > 3 else '31,13,22')]:
    ev, od = quad_sum(A, B, n1, n2)
    print('type %s: deterministic even %+.1f, odd %+.1f -> class 1 %+.1f, class 3 %+.1f' % (name, ev, od, ev + od, ev - od), flush=True)
