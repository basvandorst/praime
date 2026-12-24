# Kernel prediction of the off-diagonal part of E[L(1/2,chi_k)^2] over odd squarefree k = 1 mod 4, weight Phi(k/M).
# Off = 2 sum_{n != square} d(n) n^{-1/2} E_k[chi_k(n) V2(n pi / k)],  n = m^2 s, s > 1 squarefree.
# Systematic part of E_k[chi_{s*}(k) Phi_n(k)] (dual squares, KNOTS 9b/9m, single-character form):
#   Num_n = sum_{a odd sqfree, (a,c)=1} mu(a) * f_c * (M/(a^2 sqrt c)) * sum_{j>=1} Phihat_n(j^2 M/(a^2 c)),   f_c = 1/4 (c odd: refund of the odd-b restriction) or 1/2 (c even),
#   Phihat_n(xi) = 2 int_0^inf Phi(x) V2(n pi/(M x)) cos(2 pi xi x) dx,  Den = sum_k Phi(k/M) over the family.
# Even characters only: s = 1 mod 4 (c = s) and s = 2 s', s' = 1 mod 4 (c = 8 s'); odd characters have no systematic term.
import sys, math, numpy as np
from sympy import mobius, factorint
M = float(sys.argv[1]); fam = np.load(sys.argv[2]); k = fam['k'].astype(float); W = fam['w'].sum()
v2 = np.load('v2tab.npz'); YG, V2G = v2['YG'], v2['V2G']
def V2(y): return np.interp(np.log(np.maximum(y, 1e-5)), np.log(YG), V2G, right=0.0)
X = np.linspace(1e-4, 9.0, 3000); dx = X[1] - X[0]; PhiX = X**4 * np.exp(-X * X / 2)
NG = np.exp(np.linspace(math.log(2.0), math.log(40 * M), 400)); XI = np.linspace(0, 2.0, 81)
# table T[n_index, xi_index] = Phihat_n(xi)
COS = np.cos(2 * math.pi * np.outer(XI, X))            # 81 x 3000
T = np.empty((len(NG), len(XI)))
for i, n in enumerate(NG):
    g = PhiX * V2(n * math.pi / (M * X)); T[i] = 2 * dx * (COS @ g)
def Phihat_n(n, xi):   # vectorised in xi for one n
    i = np.interp(math.log(n), np.log(NG), np.arange(len(NG)))
    i0 = int(min(max(math.floor(i), 0), len(NG) - 2)); t = i - i0
    row = (1 - t) * T[i0] + t * T[i0 + 1]
    return np.interp(xi, XI, row, right=0.0)
SMAX = int(16 * M); AMAX = 61
# int F_n = int_0^inf Phihat_n(xi) xi^{-1/2} dxi  (the J Fhat_n(0)/2 term of the j-Poisson, cancelled analytically by sum mu(a)/a = 0)
XIm = 0.5 * (XI[1:] + XI[:-1]); dXI = XI[1] - XI[0]
IF = ((0.5 * (T[:, 1:] + T[:, :-1])) * XIm**-0.5).sum(axis=1) * dXI + T[:, 0] * 2 * math.sqrt(XI[1])   # small-xi correction: int_0^xi1 xi^-1/2 = 2 sqrt(xi1)
def IntF_n(n):
    return float(np.interp(math.log(n), np.log(NG), IF))
mus = {a: int(mobius(a)) for a in range(1, AMAX + 1, 2)}
def dm2(m):
    r = 1
    for p, e in factorint(m).items(): r *= 2 * e + 1
    return r
def cop(m):
    r = 1.0
    for p in factorint(m): r *= 1 - 1 / (p + 1)
    return r
# squarefree sieve up to SMAX
sq = np.ones(SMAX + 1, dtype=bool); sq[0] = False
for d in range(2, int(math.isqrt(SMAX)) + 1): sq[d * d::d * d] = False
omega = np.zeros(SMAX + 1, dtype=np.int32)
for p in range(2, SMAX + 1):
    if sq[p] and all(p % q for q in range(2, int(p**0.5) + 1)): omega[p::p] += 1
off = 0.0; parts = {}
for s in range(2, SMAX + 1):
    if not sq[s]: continue
    if s % 4 == 1: c = s; fc = 0.25
    elif s % 2 == 0 and (s // 2) % 4 == 1: c = 8 * (s // 2); fc = 0.5
    else: continue
    ds = 2 ** int(omega[s]); Es = 0.0
    for m in (1, 2, 3, 4, 5):
        if math.gcd(m, s) > 1: continue
        n = m * m * s; num = 0.0
        for a in range(1, AMAX + 1, 2):
            mu = mus[a]
            if mu == 0 or math.gcd(a, c) > 1: continue
            js = np.arange(1, int(a * math.sqrt(2.0 * c / M)) + 3)
            J = a * math.sqrt(c / M)
            num += mu * fc * (M / (a * a * math.sqrt(c))) * (Phihat_n(n, js * js * M / (a * a * c)).sum() - 0.5 * J * IntF_n(n))
        Es += 2 * dm2(m) * ds / math.sqrt(n) * cop(m) * num / W
    off += Es
    if s % 4 == 1: parts['odd c'] = parts.get('odd c', 0.0) + Es
    else: parts['even c'] = parts.get('even c', 0.0) + Es
print('M = %g: predicted off-diagonal of E[L^2] = %+.5f  (odd conductors %+.5f, even conductors %+.5f); Den = %.2f, SMAX = %d' % (M, off, parts.get('odd c', 0), parts.get('even c', 0), W, SMAX), flush=True)
