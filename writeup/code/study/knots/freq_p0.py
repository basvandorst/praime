# Dual frequencies l = p0 j^2 (a prime times a square) in the quadruple sums of type 31 (A,A,A,B), P = 1999, u = 1.6, primes <= X.
#   Q31^{(p0 fam)}(c) = sum_quad D^{-1/2} sum_{p0 <= X, p0 not | D} [ psi_D(p0) E(p0, J_D) + s_c chi_{-D}(p0) O(p0, J_D) ],   J_D = sqrt(D/M),
#   E(p0, J) = sum_{j odd} c^e(p0 j^2, J),  c^e(l, J) = (pi^2/(4 F0)) sum_a mu(a)/a^2 Phihat(l/(4 a^2 J^2))          (mixed type, conductor 4D, 9s)
#   O(p0, J) = sum_{j >= 1} [c(p0 j^2) + c2(p0 j^2)],  c = (pi^2/(2 F0)) sum_a mu/a^2 Phi_s(l/(a^2 J^2)),  c2 = -(1/2)(pi^2/(2F0)) sum_a mu/a^2 Phi_s(l/(2 a^2 J^2))   (odd_dual_check)
# (j, D) = 1 restriction neglected (primes >= 5, j small).  Compare with residual exact - Wick - det (142.5 / 31.1 at X = 400) and one-loop (146.8 / -9.7).
import sys, math, itertools, numpy as np; from sympy import primerange, mobius
X = int(sys.argv[1]); P0 = 2000; u = 1.6
Q = np.array(list(primerange(3, P0 + 1)), float); P = Q[-1]; M = P ** u
Qx = Q[Q <= X]; A = Qx[Qx % 4 == 1]; B = Qx[Qx % 4 == 3]; PR0 = [int(p) for p in Qx]
F0 = 3 * math.sqrt(2 * math.pi)
def Phihat(y):
    z = 2 * math.pi * np.asarray(y, float); return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z**4 - 6 * z * z + 3)
XX = np.linspace(0, 14, 28001); dX = XX[1] - XX[0]; PhiX = XX**4 * np.exp(-XX * XX / 2)
ETA = np.linspace(0, 6.0, 12001); Phis_t = np.array([2 * dX * (PhiX * np.sin(2 * math.pi * e * XX)).sum() for e in ETA])
def Phis(e): return np.interp(np.minimum(e, 6.0), ETA, Phis_t) * (e < 6.0)
AMAX = 101; MU = [(a, int(mobius(a))) for a in range(1, AMAX + 1, 2) if mobius(a) != 0]
quads = np.array([(a1, a2, a3, b) for (a1, a2, a3) in itertools.combinations(A, 3) for b in B]); D = quads.prod(axis=1); J = np.sqrt(D / M); wgt = D ** -0.5
JG = np.exp(np.linspace(math.log(J.min() * 0.99), math.log(J.max() * 1.01), 160))
def leg(n, p):
    r = int(n) % p
    return 0 if r == 0 else (1 if pow(r, (p - 1) // 2, p) == 1 else -1)
tot_e = 0.0; tot_o = 0.0; parts = []
for p0 in PR0:
    E = np.zeros(len(JG)); O = np.zeros(len(JG))
    for gi, Jg in enumerate(JG):
        e = 0.0; o = 0.0
        for a, mu in MU:
            jmax_e = int(2 * a * Jg * 1.2 / math.sqrt(p0)) + 2; j = np.arange(1, jmax_e + 1, 2); e += mu / a**2 * Phihat(p0 * j * j / (4 * a * a * Jg * Jg)).sum()
            jmax_o = int(a * Jg * math.sqrt(6 / p0)) + 2; j = np.arange(1, jmax_o + 1); l = p0 * j * j
            o += mu / a**2 * (Phis(l / (a * a * Jg * Jg)).sum() - 0.5 * Phis(l / (2 * a * a * Jg * Jg)).sum())
        E[gi] = math.pi**2 / (4 * F0) * e; O[gi] = math.pi**2 / (2 * F0) * o
    Ei = np.interp(np.log(J), np.log(JG), E); Oi = np.interp(np.log(J), np.log(JG), O)
    lp = {int(p): leg(p, p0) for p in Qx}
    psi = np.array([lp[int(q[0])] * lp[int(q[1])] * lp[int(q[2])] * lp[int(q[3])] for q in quads], float)   # (D/p0) Legendre; 0 if p0 | D
    chim = psi * (1 if p0 % 4 == 1 else -1)                                                                   # (-D/p0) = (-1/p0)(D/p0)
    ce = (wgt * psi * Ei).sum(); co = (wgt * chim * Oi).sum(); tot_e += ce; tot_o += co; parts.append((p0, ce, co))
    if p0 in (3, 5, 7, 11, 13, 31, 53, 101, 199, 397): print('   p0 <= %3d: even sum %+.2f odd sum %+.2f -> class 1 %+.2f class 3 %+.2f   (this p0: even %+.2f odd %+.2f; E(p0, J=1) %.3f, O(p0, J=1) %.3f)' % (p0, tot_e, tot_o, tot_e + tot_o, tot_e - tot_o, ce, co, np.interp(0.0, np.log(JG), E), np.interp(0.0, np.log(JG), O)), flush=True)
print('X = %d, %d quadruples: p0-square family total: even %+.2f odd %+.2f -> class 1 %+.2f class 3 %+.2f | residual exact-Wick-det +142.5 / +31.1 ; ex-Wick +164.7 / +33.3 ; one-loop +146.8 / -9.7 (X = 400)' % (X, len(quads), tot_e, tot_o, tot_e + tot_o, tot_e - tot_o))
