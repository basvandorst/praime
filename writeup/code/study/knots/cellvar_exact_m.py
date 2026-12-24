# Exact triple sums T_X(p0, c) = 2 sum_{p != p' <= X, both != p0} E_k[(p p' p0/k) | k = c mod 4] = 2 E[(S_X^2 - P2_X)(p0/k)] - (terms with p0 inside, removed),
# for prime cutoffs X (pairs with J' = sqrt(p p' p0 / M) growing with X), window Phi_4(k/M), M = P^u with P = largest prime <= P0.  Compare with the kernel sums per X.
import sys, math, numpy as np
P0 = int(sys.argv[1]); u = float(sys.argv[2]); MEXP = int(sys.argv[3]); SMALL = [3, 5]; XS = [50, 100, 200, 400, 800, 1200, P0]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1
tabs = [(-np.ones(p, dtype=np.int8)) for p in Q]
for t, p in zip(tabs, Q): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
acc = {(c, p0, X): np.zeros(3) for c in (1, 3) for p0 in SMALL for X in XS}   # W, W*(rest^2 - P2)*eps, W*S^2*eps
SEG = 600_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; w = (k / M) ** MEXP * np.exp(-(k / M) ** 2 / 2); epsk = np.where(k % 4 == 1, 1, -1).astype(np.int8)
    V = {}   # (p/k) per prime
    for p, t in zip(Q, tabs):
        v = t[k % p]
        if p % 4 == 3: v = v * epsk
        V[int(p)] = v
    for c in (1, 3):
        m = (k % 4 == c); ww = w[m]
        for p0 in SMALL:
            e = V[p0][m].astype(float)
            S = np.zeros(m.sum()); P2 = np.zeros(m.sum()); xi = 0
            for p in Q:
                p = int(p)
                if p > XS[xi]:
                    rest = S - (e if p0 <= XS[xi] else 0.0); P2r = P2 - ((e != 0).astype(float) if p0 <= XS[xi] else 0.0)
                    acc[(c, p0, XS[xi])] += [ww.sum(), (ww * (rest * rest - P2r) * e).sum(), (ww * S * S * e).sum()]
                    xi += 1
                v = V[p][m].astype(float); S += v; P2 += (v != 0)
            rest = S - e; P2r = P2 - (e != 0); acc[(c, p0, XS[xi])] += [ww.sum(), (ww * (rest * rest - P2r) * e).sum(), (ww * S * S * e).sum()]
print('P = %d, u = %.2f: exact T_X = 2 E[(rest_X^2 - P2_X) eps] (eps = (p0/k)), and 2 E[S_X^2 eps]' % (P, u))
for c in (1, 3):
    for p0 in SMALL:
        print('class %d, p0 = %2d: ' % (c, p0) + ' | '.join('X=%d: %+.1f (%+.1f)' % (X, 2 * acc[(c, p0, X)][1] / acc[(c, p0, X)][0], 2 * acc[(c, p0, X)][2] / acc[(c, p0, X)][0]) for X in XS), flush=True)
