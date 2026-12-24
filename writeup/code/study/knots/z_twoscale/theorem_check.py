# Exact per-pair check of the two-scale (2-adic) Poisson theorem for N = p p', p, p' = 1 mod 4.
#   P(N; M) = sum_{k odd sqfree} chi_N(k) Phi(k/M) = sum_{a odd, (a,N)=1} mu(a) H(N, M/a^2),   H(N, L) = sum_{m odd} chi_N(m) Phi(m/L)
#   H(N, L) = (L / (2 sqrt N)) [ sum_{e >= 0} s^e O(N, 2^e L) - s O(N, L/2) ],   s = chi_N(2),   O(N, L') = sum_{b odd in Z} chi_N(b) Phihat(L' b / N)
# Phi(x) = x^4 e^{-x^2/2}, Phihat(xi) = sqrt(2 pi) e^{-z^2/2} (z^4 - 6 z^2 + 3), z = 2 pi xi.
import sys, math, numpy as np
from sympy import primerange, mobius
M = float(sys.argv[1]); NP = int(sys.argv[2]) if len(sys.argv) > 2 else 20
Phi = lambda x: x ** 4 * np.exp(-x * x / 2)
def Phihat(xi):
    z = 2 * math.pi * np.asarray(xi, float); return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z ** 4 - 6 * z * z + 3)
XCUT = 9.0  # Phi(9) = 6561 e^{-40.5} = 1.7e-14; Phihat(z = 9): 6561*e^{-40.5}*2.5 ~ 4e-14
def leg(p):
    t = -np.ones(p, dtype=np.int8); t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1; return t
Q = [p for p in primerange(int(0.4 * M), int(0.7 * M) + 1) if p % 4 == 1]
rng = np.random.default_rng(7)
pairs = []
c1 = [p for p in Q if p % 8 == 1]; c5 = [p for p in Q if p % 8 == 5]
for _ in range(7): pairs.append(tuple(rng.choice(c1, 2, replace=False)))
for _ in range(6): pairs.append(tuple(rng.choice(c5, 2, replace=False)))
for _ in range(7): pairs.append((rng.choice(c1), rng.choice(c5)))
pairs = pairs[:NP]
tabs = {}
def chiN(n, p, pp):
    if p not in tabs: tabs[p] = leg(p)
    if pp not in tabs: tabs[pp] = leg(pp)
    return tabs[p][n % p].astype(np.float64) * tabs[pp][n % pp].astype(np.float64)
def Hdirect(N, L, p, pp):
    m = np.arange(1, int(XCUT * L) + 2, 2); return 2 * (chiN(m, p, pp) * Phi(m / L)).sum()   # m and -m
def O(N, Lp, p, pp):
    bmax = int(XCUT * N / (2 * math.pi * Lp)) + 2; b = np.arange(1, bmax + 1, 2)
    return 2 * (chiN(b, p, pp) * Phihat(Lp * b / N)).sum()
def Hpoisson(N, L, p, pp, s):
    tot = -s * O(N, L / 2, p, pp); e = 0
    while True:
        Lp = 2 ** e * L
        if 2 * math.pi * Lp / N > XCUT: break        # Phihat(Lp b/N) negligible already at b = 1
        tot += (s ** e) * O(N, Lp, p, pp); e += 1
    return (L / (2 * math.sqrt(N))) * tot
def Pdirect(N, p, pp):
    K = int(XCUT * M) + 1; sq = np.ones(K + 1, dtype=bool); sq[0] = False
    for d in range(2, int(math.isqrt(K)) + 1): sq[d * d::d * d] = False
    k = np.nonzero(sq & (np.arange(K + 1) % 2 == 1))[0]
    return (chiN(k, p, pp) * Phi(k / M)).sum()
def Pmoebius(N, p, pp):
    tot = 0.0
    for a in range(1, int(math.sqrt(XCUT * M)) + 2, 2):
        mu = int(mobius(a))
        if mu == 0: continue
        if math.gcd(a, int(N)) != 1: continue
        tot += mu * Hdirect(N, M / a / a, p, pp)
    return 0.5 * tot   # H runs over odd m in Z (both signs); P over k >= 1
print('M = %.0f, %d pairs; checks: H direct vs Poisson(e-expansion) at a = 1, 3, 5, 7; P (k >= 1) direct vs (1/2) Moebius sum of H (m in Z)' % (M, len(pairs)))
worstH = 0.0; worstP = 0.0
for (p, pp) in pairs:
    p, pp = int(p), int(pp); N = p * pp; s = (1 if p % 8 == 1 else -1) * (1 if pp % 8 == 1 else -1)
    row = []
    for a in (1, 3, 5, 7):
        L = M / a / a; hd = Hdirect(N, L, p, pp); hp = Hpoisson(N, L, p, pp, s)
        scale = max(1.0, abs(hd)); worstH = max(worstH, abs(hd - hp) / scale); row.append((hd, hp))
    Pd = Pdirect(N, p, pp); Pm = Pmoebius(N, p, pp); worstP = max(worstP, abs(Pd - Pm) / max(1.0, abs(Pd)))
    print('p=%6d p\'=%6d s=%+d | a=1: %+12.6f %+12.6f | a=3: %+10.6f %+10.6f | a=5: %+9.6f %+9.6f | a=7: %+9.6f %+9.6f | P: %+12.6f %+12.6f' % ((p, pp, s) + row[0] + row[1] + row[2] + row[3] + (Pd, Pm)))
print('worst relative (to max(1,|value|)) difference: H direct vs Poisson %.2e ; P direct vs Moebius %.2e' % (worstH, worstP))
