# Exact triple sums restricted to pairs with BOTH primes in (X0, P]: T = 2 sum_{p != p' in (X0,P]} E[(p p' p0 / k) | c]; plus the direct-kernel prediction for the same set.
import sys, math, numpy as np; from kern_p0 import build_p0; from kern_direct import build_odd
P0 = int(sys.argv[1]); u = float(sys.argv[2]); X0 = int(sys.argv[3]); SMALL = [3, 5]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1; QB = Q[Q > X0]
tabs = {int(p): (-np.ones(p, dtype=np.int8)) for p in Q}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
acc = {(c, p0): np.zeros(2) for c in (1, 3) for p0 in SMALL}
SEG = 3_000_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); epsk = np.where(k % 4 == 1, 1, -1).astype(np.int32)
    def V(p):
        v = tabs[p][k % p].astype(np.int32); return v * epsk if p % 4 == 3 else v
    S = np.zeros(len(k)); P2 = np.zeros(len(k))
    for p in QB:
        v = V(int(p)).astype(float); S += v; P2 += (v != 0)
    for c in (1, 3):
        m = (k % 4 == c); ww = w[m]
        for p0 in SMALL:
            e = V(p0)[m].astype(float); acc[(c, p0)] += [ww.sum(), (ww * (S[m] ** 2 - P2[m]) * e).sum()]
print('P = %d, u = %.2f, pairs with both primes in (%d, %d]:' % (P, u, X0, P))
for p0 in SMALL:
    KE = build_p0(4, p0); KO = build_odd((p0,)); D = np.outer(QB, QB) * p0; np.fill_diagonal(D, 0.0); Dm = D[D > 0]; J = np.sqrt(Dm / M); wgt = Dm ** -0.5
    same = np.mod(Dm, 4) == 1; ke = np.where(same, KE['Ks'](J), KE['Km'](J)); ko = np.where(same, KO['Ko4'](J), KO['Ko'](J))
    e = -2 * (wgt * ke).sum(); o = -2 * (wgt * ko).sum(); t1 = 2 * acc[(1, p0)][1] / acc[(1, p0)][0]; t3 = 2 * acc[(3, p0)][1] / acc[(3, p0)][0]
    print('   p0 = %d: J\' range %.1f-%.1f, sum 2wgt = %.1f | exact class 1 %+.2f class 3 %+.2f -> even %+.2f odd %+.2f | predicted even %+.2f odd %+.2f' % (p0, J.min(), J.max(), 2 * wgt.sum(), t1, t3, (t1 + t3) / 2, (t1 - t3) / 2, e, o), flush=True)
