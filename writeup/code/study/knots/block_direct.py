# Direct per-triple exact means at FIXED M = 1999^1.6 for the failing block p in (100,400), p' in (400,800), p0 = 3; binned by J' and type; vs corrected kernel.
import sys, math, numpy as np; from kern_p0 import build_p0; from sympy import primerange
p0 = 3; K = build_p0(4, p0); P = 1999; M = P ** 1.6; KM = int(7.5 * M) + 1
k = np.arange(1, KM + 1, 2); sq = np.ones(len(k), dtype=bool)
for d in range(3, math.isqrt(KM) + 1, 2): sq[(d * d - 1) // 2::d * d] = False
k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); c1 = k % 4 == 1; W1 = w[c1].sum(); W3 = w[~c1].sum(); Wa = w.sum(); epsk = np.where(c1, 1.0, -1.0)
cache = {}
def leg(r):
    if r not in cache:
        t = -np.ones(r, dtype=np.int8); t[0] = 0; t[(np.arange(1, r) ** 2) % r] = 1; v = t[k % r].astype(np.float32)
        cache[r] = (v * epsk).astype(np.float32) if r % 4 == 3 else v
    return cache[r]
e3 = leg(3); PA = [p for p in primerange(100, 400)]; PB = [p for p in primerange(400, 800)]
rows = []
for p in PA:
    vp = leg(p) * e3
    for q in PB:
        chi = vp * leg(q); D = p0 * p * q; J = math.sqrt(D / M)
        m1 = float((w[c1] * chi[c1]).sum() / W1); m3 = float((w[~c1] * chi[~c1]).sum() / W3)
        if D % 4 == 1: kk = K['Ks'](J)[0]; pr1 = pr3 = -kk / math.sqrt(D)
        else: pr1 = -(K['Km'](J)[0] + K['Ko'](J)[0]) / math.sqrt(D); pr3 = -(K['Km'](J)[0] - K['Ko'](J)[0]) / math.sqrt(D)
        rows.append((D, J, D % 4, m1, m3, pr1, pr3))
    print('p = %d done' % p, flush=True)
R = np.array(rows); np.save('block_direct.npy', R)
print('block (100,400)x(400,800), %d triples: 4*sum exact class 1 %+.2f (pred %+.2f); class 3 %+.2f (pred %+.2f)' % (len(R), 4 * R[:, 3].sum(), 4 * R[:, 5].sum(), 4 * R[:, 4].sum(), 4 * R[:, 6].sum()))
for typ, name in ((1, 'same-type'), (3, 'mixed')):
    for lo, hi in ((0.7, 1.0), (1.0, 1.3), (1.3, 1.6), (1.6, 1.9), (1.9, 2.3)):
        m = (R[:, 2] == typ) & (R[:, 1] >= lo) & (R[:, 1] < hi)
        if m.sum() == 0: continue
        sd = np.sqrt(R[m, 0]); print('   %s J\' in [%.1f,%.1f) n=%d: sqrtD*E class 1 exact %+.3f +- %.3f pred %+.3f | class 3 exact %+.3f +- %.3f pred %+.3f' % (name, lo, hi, m.sum(), (sd * R[m, 3]).mean(), (sd * R[m, 3]).std() / math.sqrt(m.sum()), (sd * R[m, 5]).mean(), (sd * R[m, 4]).mean(), (sd * R[m, 4]).std() / math.sqrt(m.sum()), (sd * R[m, 6]).mean()), flush=True)
