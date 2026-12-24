# Dual non-square content (a = 1 and a = 3 terms) for pairs p, p' in a bin [L1 M, L2 M], by dual frequency n: where does the self-dual remainder sit?
import sys, math, numpy as np; from sympy import primerange
M = float(sys.argv[1]); L1 = float(sys.argv[2]); L2 = float(sys.argv[3]); AS = [int(x) for x in sys.argv[4:]] or [1]
Q = np.array([p for p in primerange(int(L1 * M), int(L2 * M) + 1) if p % 4 == 1]); N = len(Q)
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
def Fh(xi): z = 2 * np.pi * xi; return math.sqrt(2 * np.pi) * (z ** 4 - 6 * z ** 2 + 3) * np.exp(-z * z / 2)
I, Jx = np.triu_indices(N, 1); p1 = Q[I]; p2 = Q[Jx]; D = p1.astype(float) * p2
c2 = lambda p: np.where((p % 8 == 1) | (p % 8 == 7), 1, -1); chi2 = c2(p1) * c2(p2)
W2 = 2 * (D ** -0.5).sum()   # ordered pairs
Den = 0.0; from sympy import mobius
for a in range(1, int(math.sqrt(7.5 * M)) + 2, 2):
    mu = int(mobius(a)); b = np.arange(1, int(7.5 * M / a / a) + 2, 2); Den += mu * ((a * a * b / M) ** 4 * np.exp(-(a * a * b / M) ** 2 / 2)).sum() if mu else 0
print('M = %.0f, primes in [%.2f M, %.2f M]: %d primes, %d pairs, W^2 = %.3f' % (M, L1, L2, N, len(D), W2))
edges = [0, 10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000, 300000, 10**9]
for a in AS:
    ok = ((p1 % a != 0) & (p2 % a != 0)) if a > 1 else np.ones(len(D), dtype=bool); NMAX = int(2.6 * a * a * D.max() / M) + 2; CH = max(1, 3_000_000 // len(D))
    sq = 0.0; nsb = np.zeros(len(edges) - 1); pn = np.zeros(len(edges) - 1)  # pn: n = p or p' (zero) count check
    for lo in range(1, NMAX + 1, CH):
        n = np.arange(lo, min(lo + CH, NMAX + 1)); X1 = np.stack([tabs[int(p)][n % p] for p in Q]).astype(np.int8)
        chiD = X1[I].astype(float) * X1[Jx].astype(float); xi = np.outer(1 / (a * a * D), n) * M
        wgt = (M / (a * a * np.sqrt(D)))[:, None] * (Fh(xi) - (chi2[:, None] / 2) * Fh(xi / 2)); val = (chiD * wgt)[ok]
        r = np.sqrt(n).astype(int); issq = (r * r == n); sq += val[:, issq].sum(); nsv = val[:, ~issq].sum(axis=0); nn = n[~issq]
        for bi in range(len(edges) - 1): nsb[bi] += nsv[(nn > edges[bi]) & (nn <= edges[bi + 1])].sum()
    f = 4 / Den / W2   # ordered pairs x (n, -n), in kernel units of the bin
    print('  a = %d: dual squares %+.4f  non-squares total %+.4f   by n: ' % (a, sq * f, nsb.sum() * f) + ' '.join('(%g,%g]:%+.3f' % (edges[i], edges[i + 1], nsb[i] * f) for i in range(len(edges) - 1) if abs(nsb[i] * f) > 1e-4), flush=True)
