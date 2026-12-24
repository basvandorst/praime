# Which pair population fails?  Exact block sums at fixed M = 1999^1.6, p0 = 3:  B(I, I') = 2 sum_{p in I, p' in I', p != p'} E[(p p' p0/k) | class] = 2 E[rest_I rest_I' eps] (minus diagonal if I = I')
# for prime blocks I = [3,100), [100,400), [400,800), [800,1200), [1200,2000); vs the corrected-kernel prediction for the same blocks.
import sys, math, numpy as np; from kern_p0 import build_p0; from sympy import primerange
p0 = 3; K = build_p0(4, p0); P = 1999; u = 1.6; M = P ** u; KM = int(7.5 * M) + 1
edges = [3, 100, 400, 800, 1200, 2000]; blocks = [(edges[i], edges[i + 1]) for i in range(5)]
k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); c1 = k % 4 == 1; epsk = np.where(c1, 1.0, -1.0)
def leg(r):
    t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; v = t[k % r].astype(float)
    return v * epsk if r % 4 == 3 else v
eps = leg(3)
R = []; P2 = []
for lo, hi in blocks:
    r = np.zeros(len(k)); p2 = np.zeros(len(k))
    for p in primerange(lo, hi):
        if p == p0: continue
        v = leg(int(p)); r += v; p2 += (v != 0)
    R.append(r); P2.append(p2)
W1 = w[c1].sum(); W3 = w[~c1].sum()
print('exact block sums (class 1 | class 3) vs corrected-kernel prediction; M = %.0f' % M)
for i in range(5):
    for j in range(i, 5):
        q = R[i] * R[j] - (P2[i] if i == j else 0.0); mult = 2 if i == j else 4   # 2 sum_{ordered} ; cross blocks: both orders -> x2 more
        e1 = mult * (w[c1] * q[c1] * eps[c1]).sum() / W1 / (2 if i == j else 2); e3 = mult * (w[~c1] * q[~c1] * eps[~c1]).sum() / W3 / (2 if i == j else 2)
        # note: for i == j, R^2 - P2 already counts ordered pairs; for i != j, R_i R_j counts each unordered pair once -> x2 for ordered.  T = 2 * ordered sum.
        pi = [p for p in primerange(*blocks[i]) if p != p0]; pj = [p for p in primerange(*blocks[j]) if p != p0]
        t1 = 0.0; t3 = 0.0
        for p in pi:
            for q_ in pj:
                if p == q_: continue
                D = p0 * p * q_; J = math.sqrt(D / M)
                if D % 4 == 1: kk = K['Ks'](J)[0]; a1 = a3 = -kk / math.sqrt(D)
                else: a1 = -(K['Km'](J)[0] + K['Ko'](J)[0]) / math.sqrt(D); a3 = -(K['Km'](J)[0] - K['Ko'](J)[0]) / math.sqrt(D)
                t1 += a1; t3 += a3
        t1 *= 2 * (1 if i == j else 2); t3 *= 2 * (1 if i == j else 2)
        print('blocks %-12s x %-12s: exact %+7.2f | %+7.2f   pred %+7.2f | %+7.2f' % (str(blocks[i]), str(blocks[j]), e1, e3, t1, t3), flush=True)
