# One-loop test: the quadruple sums as sums over an intermediate prime p0 of products of two triple sums,
#   L31(c) = 3 sum_{p0} T^{AA}_{p0}(c) T^{AB}_{p0}(c),  L13 = 3 sum T^{BB} T^{AB},  L22 = sum [T^{AA} T^{BB} + 2 (T^{AB})^2],
# with T^{XY}_{p0}(c) = - sum_{p in X, p' in Y, distinct, != p0} (p0 p p')^{-1/2} [K_even^{(p0)} + s_c K_odd^{(p0)}](sqrt(p0 p p'/M)) from the kernel law
# (restriction by the shortcut K(J) - K(J/p0), even and odd; a-restriction neglected).  By cutoff X (primes <= X in the triples and p0 <= X).
# Compare with the residuals exact - Wick - det and exact - Wick of quad_det_X.log.
import sys, math, numpy as np; from kern_m import build; from kern_direct import build_odd; from sympy import primerange
P0 = 2000; u = 1.6; XS = [100, 200, 400, 800, 1200, 2000]
Q = np.array(list(primerange(3, P0 + 1)), float); P = Q[-1]; M = P ** u; K = build(4); KO = build_odd(())
def kern(same, J):
    ke = np.where(same, K['Ks'](J), K['Km'](J)); ko = np.where(same, KO['Ko4'](J), KO['Ko'](J)); return ke, ko
def T(p0, X1, Y1):
    """ordered pairs p in X1, p' in Y1, p != p', both != p0: returns (even, odd) parts of sum E[(p0 p p'/k)|c] = even + s_c odd"""
    X1 = X1[X1 != p0]; Y1 = Y1[Y1 != p0]; Pa = np.repeat(X1, len(Y1)); Pb = np.tile(Y1, len(X1)); m = Pa != Pb; Pa = Pa[m]; Pb = Pb[m]
    if len(Pa) == 0: return 0.0, 0.0
    D = p0 * Pa * Pb; J = np.sqrt(D / M); wgt = D ** -0.5; same = np.mod(D, 4) == 1
    ke, ko = kern(same, J); ke2, ko2 = kern(same, J / p0)
    return -(wgt * (ke - ke2)).sum(), -(wgt * (ko - ko2)).sum()
RES = {('31', 1): [-7.6, 8.9, 142.5, 588.2, 1013.8, 1718.0], ('31', 3): [0.5, 6.0, 31.1, 75.5, 8.3, 87.4], ('13', 1): [-13.0, 5.4, 170.2, 679.2, 1180.6, 1927.7], ('13', 3): [-0.2, 11.6, 26.6, 101.6, -26.0, -115.4],
       ('22', 1): [-6.7, -32.9, -64.9, -158.6, -330.8, -585.5], ('22', 3): [-12.5, -78.1, -189.9, -188.3, 152.8, 1133.5]}
DET = {('31', 1): [-1.5, 0.8, 22.2, 112.8, 217.8, 357.3], ('31', 3): [0.0, 1.1, 2.2, -2.9, -44.3, -285.6], ('13', 1): [-2.7, 0.0, 26.4, 134.5, 259.7, 435.3], ('13', 3): [-0.1, 1.6, 3.3, -2.8, -47.5, -313.5],
       ('22', 1): [-2.1, -11.5, -30.7, -54.4, -39.9, 134.2], ('22', 3): [-3.6, -24.8, -66.9, -126.6, -120.0, 104.9]}
for i, X in enumerate(XS):
    Qx = Q[Q <= X]; A = Qx[Qx % 4 == 1]; B = Qx[Qx % 4 == 3]
    L = {c: {'31': 0.0, '13': 0.0, '22': 0.0} for c in (1, 3)}; cum = []
    for p0 in Qx:
        taa = T(p0, A, A); tab = T(p0, A, B); tbb = T(p0, B, B)
        for c, s in ((1, 1.0), (3, -1.0)):
            TAA = taa[0] + s * taa[1]; TAB = tab[0] + s * tab[1]; TBB = tbb[0] + s * tbb[1]
            L[c]['31'] += 3 * TAA * TAB; L[c]['13'] += 3 * TBB * TAB; L[c]['22'] += TAA * TBB + 2 * TAB * TAB
        if p0 in (3.0, 13.0, 53.0, 199.0, 997.0): cum.append('p0<=%d: L31(c1) %+.0f' % (p0, L[1]['31']))
    print('X = %4d: ' % X + ' | '.join('%s: one-loop c1 %+7.1f c3 %+7.1f ; residual(ex-Wick-det) %+7.1f / %+7.1f ; ex-Wick %+7.1f / %+7.1f' % (t, L[1][t], L[3][t], RES[(t, 1)][i], RES[(t, 3)][i], RES[(t, 1)][i] + DET[(t, 1)][i], RES[(t, 3)][i] + DET[(t, 3)][i]) for t in ('31', '13', '22')), flush=True)
    print('          convergence in p0: ' + '; '.join(cum), flush=True)
