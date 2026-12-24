# In-situ test: M fixed = 1999^1.6 (as in the variance law), p0 = 3; random pairs (p, p') from shells; exact E_k[(p p' p0/k) | class] vs corrected triple kernel.
import sys, math, numpy as np; from kern_p0 import build_p0; from sympy import primerange
rng = np.random.default_rng(7); p0 = 3; K = build_p0(4, p0)
P = 1999; M = P ** 1.6; KM = int(7.5 * M) + 1
k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); c1 = k % 4 == 1; W1 = w[c1].sum(); W3 = w[~c1].sum(); epsk = np.where(c1, 1.0, -1.0)
def leg(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; v = t[k % r].astype(float)
    return v * epsk if r % 4 == 3 else v
V3 = leg(3)
for lo, hi, n in ((100, 400, 150), (400, 800, 250), (800, 1200, 250), (1200, 2000, 250)):
    pr = [p for p in primerange(lo, hi)]; ex1 = []; ex3 = []; pr1 = []; pr3 = []
    for _ in range(n):
        p, q = rng.choice(pr, 2, replace=False); D = p0 * p * q; J = math.sqrt(D / M); chi = V3 * leg(int(p)) * leg(int(q))
        ex1.append((w[c1] * chi[c1]).sum() / W1); ex3.append((w[~c1] * chi[~c1]).sum() / W3)
        if D % 4 == 1: kk = K['Ks'](J)[0]; pr1.append(-kk / math.sqrt(D)); pr3.append(-kk / math.sqrt(D))
        else: pr1.append(-(K['Km'](J)[0] + K['Ko'](J)[0]) / math.sqrt(D)); pr3.append(-(K['Km'](J)[0] - K['Ko'](J)[0]) / math.sqrt(D))
    ex1, ex3, pr1, pr3 = map(np.array, (ex1, ex3, pr1, pr3)); Jr = (math.sqrt(p0 * lo * lo / M), math.sqrt(p0 * hi * hi / M))
    print('shell [%d, %d) J\' in [%.1f, %.1f], n = %d: class 1: mean exact %+.3e +- %.1e, mean pred %+.3e | class 3: exact %+.3e +- %.1e, pred %+.3e   (x1e4)' % (lo, hi, Jr[0], Jr[1], n, ex1.mean(), ex1.std() / math.sqrt(n), pr1.mean(), ex3.mean(), ex3.std() / math.sqrt(n), pr3.mean()), flush=True)
