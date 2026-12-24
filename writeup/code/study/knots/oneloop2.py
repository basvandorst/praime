# One-loop products split into even*even, odd*odd and the cross terms, per type, at X = 800 and 2000 (P = 1999, u = 1.6).
#   T_{p0}^{XY} = e + s_c o.  Pairing products: (e + s o)(e' + s o') = (ee' + oo') + s (eo' + oe').
# Exact targets (quad_X / quad_det_X logs): ex - Wick and det, split into even = (c1 + c3)/2 and odd = (c1 - c3)/2.
import math, numpy as np; from kern_m import build; from kern_direct import build_odd; from sympy import primerange
P0 = 2000; u = 1.6; Q = np.array(list(primerange(3, P0 + 1)), float); P = Q[-1]; M = P ** u; K = build(4); KO = build_odd(())
def kern(same, J):
    return np.where(same, K['Ks'](J), K['Km'](J)), np.where(same, KO['Ko4'](J), KO['Ko'](J))
def T(p0, X1, Y1):
    X1 = X1[X1 != p0]; Y1 = Y1[Y1 != p0]; Pa = np.repeat(X1, len(Y1)); Pb = np.tile(Y1, len(X1)); m = Pa != Pb; Pa = Pa[m]; Pb = Pb[m]
    if len(Pa) == 0: return 0.0, 0.0
    D = p0 * Pa * Pb; J = np.sqrt(D / M); wgt = D ** -0.5; same = np.mod(D, 4) == 1; ke, ko = kern(same, J); ke2, ko2 = kern(same, J / p0)
    return -(wgt * (ke - ke2)).sum(), -(wgt * (ko - ko2)).sum()
EXW = {800: {'31': (701.0, 72.6), '13': (813.7, 98.8), '22': (-213.0, -314.9)}, 2000: {'31': (2075.3, -198.2), '13': (2363.0, -428.9), '22': (-451.3, 1238.4)}}
DET = {800: {'31': (55.0, 57.8), '13': (65.9, 68.6), '22': (-90.5, 36.1)}, 2000: {'31': (35.9, 321.4), '13': (60.9, 374.4), '22': (119.6, 14.6)}}
for X in (800, 2000):
    Qx = Q[Q <= X]; A = Qx[Qx % 4 == 1]; B = Qx[Qx % 4 == 3]
    S = {t: dict(ee=0.0, oo=0.0, eo=0.0) for t in ('31', '13', '22')}
    for p0 in Qx:
        taa = T(p0, A, A); tab = T(p0, A, B); tbb = T(p0, B, B)
        def add(t, w, x, y): S[t]['ee'] += w * x[0] * y[0]; S[t]['oo'] += w * x[1] * y[1]; S[t]['eo'] += w * (x[0] * y[1] + x[1] * y[0])
        add('31', 3, taa, tab); add('13', 3, tbb, tab); add('22', 1, taa, tbb); add('22', 2, tab, tab)
    for t in ('31', '13', '22'):
        c1, c3 = EXW[X][t]; de, do = DET[X][t]; ex_e = (c1 + c3) / 2 - de; ex_o = (c1 - c3) / 2 - do
        print('X = %4d type %s: one-loop ee %+8.1f  oo %+8.1f  cross(eo+oe) %+8.1f | exact-Wick-det: even %+8.1f  odd %+8.1f | even candidates: ee+oo %+8.1f, ee-oo %+8.1f, ee %+8.1f' % (X, t, S[t]['ee'], S[t]['oo'], S[t]['eo'], ex_e, ex_o, S[t]['ee'] + S[t]['oo'], S[t]['ee'] - S[t]['oo'], S[t]['ee']), flush=True)
