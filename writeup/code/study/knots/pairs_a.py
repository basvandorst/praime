# Pair variance deficit by Möbius index a and by modulus b (k = a^2 b), primes 1 mod 4 up to P, window Phi_4, M = P^u:
#   E[S^2] - E[N] = sum_a mu(a) sum_{b odd} Phi(a^2 b/M) T_a(b) / Den,  T_a(b) = Shat_a(b)^2 - P1_a(b),  Shat_a(b) = sum_{p not | a} (p/b).
# Split per a into b = squares (the k-side plateau) and non-squares, and the non-squares by size of b. Kernel-law value for comparison from kern_m.
import sys, math, numpy as np; from sympy import primerange, mobius; from kern_m import build
P0 = int(sys.argv[1]); u = float(sys.argv[2])
Q = np.array([p for p in primerange(5, P0 + 1) if p % 4 == 1]); P = int(Q[-1]) if Q[-1] % 4 == 1 else int(Q[-1]); P = int(max(primerange(3, P0 + 1))); M = P ** u; N = len(Q)
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
K = build(4); D = np.outer(Q.astype(float), Q.astype(float)); np.fill_diagonal(D, 0.0); Dm = D[D > 0]; J = np.sqrt(Dm / M)
kern = -(Dm ** -0.5 * K['Ks'](J)).sum()   # kernel-law pair term (same-type, class-even; all k, no class split)
AM = int(math.sqrt(7.5 * M)) + 1; Den = 0.0; tot = 0.0; parts = []
BB = [10, 100, 1000, 10000, 100000, 10**9]
for a in range(1, AM + 1, 2):
    mu = int(mobius(a))
    if mu == 0: continue
    BM = int(7.5 * M / (a * a)) + 1; b = np.arange(1, BM + 1, 2); w = (a * a * b / M) ** 4 * np.exp(-(a * a * b / M) ** 2 / 2)
    S = np.zeros(len(b)); P1 = np.zeros(len(b))
    for p in Q:
        if a % p == 0: continue
        v = tabs[int(p)][b % p].astype(float); S += v; P1 += (v != 0)
    T = S * S - P1; sq = np.zeros(len(b), dtype=bool); j = np.arange(1, math.isqrt(BM) + 1, 2); sq[(j * j - 1) // 2] = True
    Den += mu * w.sum(); tot += mu * (w * T).sum()
    bybin = [mu * (w * T * (~sq) * (b <= hi) * (b > lo)).sum() for lo, hi in zip([0] + BB[:-1], BB)]
    parts.append((a, mu * (w * T * sq).sum(), mu * (w * T * (~sq)).sum(), bybin))
W2 = (Q ** -0.5).sum() ** 2 - (1 / Q).sum()
print('P = %d, u = %.2f, N = %d, W^2 = %.3f: exact pair term (E[S^2] - E[N]) = %+.4f, kernel law %+.4f, excess %+.4f  (kernel units: exact %+.4f, kernel %+.4f, excess %+.4f)' % (P, u, N, W2, tot / Den, kern, tot / Den - kern, -tot / Den / W2, -kern / W2, -(tot / Den - kern) / W2))
sqs = sum(p[1] for p in parts) / Den; nss = sum(p[2] for p in parts) / Den
print('   k-side squares (all a): %+.4f ; non-squares (all a): %+.4f' % (sqs, nss))
for a, s, n, bb in parts[:8]: print('   a = %2d: squares %+.4f  non-squares %+.4f  [ns by b: ' % (a, s / Den, n / Den) + ' '.join('<=%g: %+.4f' % (hi, x / Den) for hi, x in zip(BB, bb)) + ']')
print('   non-squares by b, all a: ' + ' '.join('<=%g: %+.4f' % (hi, sum(p[3][i] for p in parts) / Den) for i, hi in enumerate(BB)))
