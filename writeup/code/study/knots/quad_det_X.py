# Deterministic (restricted-kernel) quadruple terms by cutoff X, and the balance Q_exact - Wick - det per class and type (exact numbers from quad_X_P2000_u16.log).
import sys, math, itertools, numpy as np; from kern_m import build; from kern_direct import build_odd; from sympy import primerange
P0 = 2000; u = 1.6; XS = [100, 200, 400, 800, 1200, 2000]
Q = np.array(list(primerange(3, P0 + 1)), float); P = Q[-1]; M = P ** u; K = build(4); KO = build_odd(())
EX = {1: {'31': [-9.1, 9.8, 170.0, 816.4, 1540.4, 3281.8], '13': [-15.7, 5.6, 202.4, 944.6, 1798.6, 3752.3], '22': [-8.8, -44.2, -90.4, -6.7, 291.9, 1137.1]},
      3: {'31': [0.5, 7.2, 33.7, 55.9, -24.7, -254.6], '13': [-0.3, 13.3, 30.3, 78.1, -63.7, -488.5], '22': [-16.1, -102.8, -254.4, -295.7, 54.0, 1580.8]}}
WICK = {1: {'31': [0.0, 0.1, 5.3, 115.4, 308.8, 1206.5], '13': [0.0, 0.2, 5.8, 130.9, 358.3, 1389.3], '22': [0.0, 0.2, 5.2, 206.3, 662.6, 1588.4]},
        3: {'31': [0.0, 0.1, 0.4, -16.7, 11.3, -56.4], '13': [0.0, 0.1, 0.4, -20.7, 9.8, -59.6], '22': [0.0, 0.1, 2.4, 19.2, 21.2, 342.4]}}
def quad_sum(T1, T2, n1, n2):
    same = ((n2 % 2) == 0); ke = K['Ks'] if same else K['Km']; ko = KO['Ko4'] if same else KO['Ko']
    ev = 0.0; od = 0.0
    c1 = list(itertools.combinations(range(len(T1)), n1)); c2 = list(itertools.combinations(range(len(T2)), n2))
    if not c1 or not c2: return 0.0, 0.0
    P1 = np.array([[T1[i] for i in c] for c in c1]); P2 = np.array([[T2[i] for i in c] for c in c2]); CH = max(1, 3_000_000 // len(P2))
    for s in range(0, len(P1), CH):
        p1 = P1[s:s + CH]
        primes = np.concatenate([np.repeat(p1[:, None, :], len(P2), axis=1), np.repeat(P2[None, :, :], len(p1), axis=0)], axis=2).reshape(-1, n1 + n2)
        D = primes.prod(axis=1); J = np.sqrt(D / M); wgt = D ** -0.5; e = np.zeros(len(D)); o = np.zeros(len(D))
        for r in range(0, 5):
            for idx in itertools.combinations(range(4), r):
                d = primes[:, list(idx)].prod(axis=1) if r else np.ones(len(D)); mu = (-1) ** r; e += mu * ke(J / d); o += mu * ko(J / d)
        ev += (wgt * e).sum(); od += (wgt * o).sum()
    return -ev, -od
for name, n1, n2 in (('31', 3, 1), ('13', 1, 3), ('22', 2, 2)):
    for i, X in enumerate(XS):
        Qx = Q[Q <= X]; A = Qx[Qx % 4 == 1]; B = Qx[Qx % 4 == 3]; ev, od = quad_sum(A, B, n1, n2)
        r1 = EX[1][name][i] - WICK[1][name][i] - (ev + od); r3 = EX[3][name][i] - WICK[3][name][i] - (ev - od)
        print('type %s X=%4d: det class 1 %+8.1f class 3 %+8.1f (even %+7.1f odd %+7.1f) | exact %+8.1f / %+8.1f | Wick %+7.1f / %+7.1f | residual exact-Wick-det %+8.1f / %+8.1f' % (name, X, ev + od, ev - od, ev, od, EX[1][name][i], EX[3][name][i], WICK[1][name][i], WICK[3][name][i], r1, r3), flush=True)
