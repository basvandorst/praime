# Per-quadruple means E_k[(k/p1 p2 p3 q) | k = c mod 4] for random distinct quadruples (3 primes = 1 mod 4, one = 3 mod 4) at P = 1999, u = 1.6,
# weights Phi_4(k/M), odd squarefree k.  Overall mean must reproduce Q31 / (#quadruples) = 3281.8 / (C(147,3) * 155) = 4.08e-5 (class 1), 3.2e-6 (class 3).
# Output: mean and s.e. of the per-quadruple means; dependence on D (bins of log D) and on the smallest prime in the quadruple.
import sys, math, numpy as np
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1); NQ = int(sys.argv[2]) if len(sys.argv) > 2 else 600
P0 = 2000; u = 1.6
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1
Q1 = Q[Q % 4 == 1]; Q3 = Q[Q % 4 == 3]
k = np.arange(1, KMAX + 1, 2); sq = np.ones(len(k), dtype=bool)
for d in range(3, math.isqrt(KMAX) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); c1 = k % 4 == 1; W1 = w[c1].sum(); W3 = w[~c1].sum()
tabs = {int(p): None for p in Q}
for p in tabs:
    t = -np.ones(p, dtype=np.int8); t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1; tabs[p] = t
res = []
for it in range(NQ):
    ps = rng.choice(Q1, 3, replace=False); q = int(rng.choice(Q3))
    chi = tabs[q][k % q].astype(np.int8)
    for p in ps: chi = chi * tabs[int(p)][k % int(p)]
    chi = chi.astype(float)
    m1 = (w[c1] * chi[c1]).sum() / W1; m3 = (w[~c1] * chi[~c1]).sum() / W3
    D = float(np.prod(ps.astype(float))) * q; res.append((D, min(ps.min(), q), m1, m3))
res = np.array(res)
print('P = %d, u = %.1f, %d quadruples: class 1 mean %.3e +- %.3e (target 4.08e-5), class 3 mean %.3e +- %.3e (target 3.2e-6); per-quadruple sd %.3e, %.3e; M^-1/2 = %.3e' % (P, u, NQ, res[:, 2].mean(), res[:, 2].std() / math.sqrt(NQ), res[:, 3].mean(), res[:, 3].std() / math.sqrt(NQ), res[:, 2].std(), res[:, 3].std(), M**-0.5))
lD = np.log10(res[:, 0]); edges = np.quantile(lD, [0, .25, .5, .75, 1])
for i in range(4):
    m = (lD >= edges[i]) & (lD <= edges[i + 1]); print('   log10 D in [%.2f, %.2f] (n = %d): class 1 mean %.3e +- %.3e, class 3 %.3e +- %.3e' % (edges[i], edges[i + 1], m.sum(), res[m, 2].mean(), res[m, 2].std() / math.sqrt(m.sum()), res[m, 3].mean(), res[m, 3].std() / math.sqrt(m.sum())))
sm = res[:, 1]; edges = np.quantile(sm, [0, .25, .5, .75, 1])
for i in range(4):
    m = (sm >= edges[i]) & (sm <= edges[i + 1]); print('   smallest prime in [%d, %d] (n = %d): class 1 mean %.3e +- %.3e, class 3 %.3e +- %.3e' % (edges[i], edges[i + 1], m.sum(), res[m, 2].mean(), res[m, 2].std() / math.sqrt(m.sum()), res[m, 3].mean(), res[m, 3].std() / math.sqrt(m.sum())), flush=True)
np.save('quad_sample.npy', res)
