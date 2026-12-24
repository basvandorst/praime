# Two-small-prime modulation (the simplest quadruple term): X_{p0 q0}(c) = 2 sum_{p != p', both not in {p0,q0}} E[(p0 q0 p p'/k) | c], exact, by cutoff X;
# and the deterministic prediction -2 sum (p0 q0 p p')^{-1/2} sum_{d | p0 q0} mu(d) [K_even(J/d) + s_c K_odd^{(p0,q0)}(J/d)] with J = sqrt(p0 q0 p p'/M)
# (even: a-restriction to p0 only via kern_p0 then inclusion-exclusion in q0; odd: direct sum restricted to both).
import sys, math, numpy as np; from kern_p0 import build_p0; from kern_direct import build_odd
P0 = int(sys.argv[1]); u = float(sys.argv[2]); PAIRS = [(3, 5), (3, 7), (5, 7), (3, 11), (3, 13), (5, 11)]; XS = [200, 400, 800, P0]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q >= 3]; P = int(Q[-1]); M = P ** u; KMAX = int(7.5 * M) + 1
tabs = {int(p): (-np.ones(p, dtype=np.int8)) for p in Q}
for p, t in tabs.items(): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
acc = {(c, pq, X): np.zeros(2) for c in (1, 3) for pq in PAIRS for X in XS}
SEG = 600_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); epsk = np.where(k % 4 == 1, 1, -1).astype(np.int8)
    V = {}
    for p in Q:
        v = tabs[int(p)][k % p]; V[int(p)] = v * epsk if p % 4 == 3 else v
    for c in (1, 3):
        m = (k % 4 == c); ww = w[m]
        for pq in PAIRS:
            e = (V[pq[0]][m].astype(float)) * (V[pq[1]][m].astype(float))
            S = np.zeros(m.sum()); P2 = np.zeros(m.sum()); xi = 0
            for p in Q:
                p = int(p)
                if p in pq: continue
                while p > XS[xi]:
                    acc[(c, pq, XS[xi])] += [ww.sum(), (ww * (S * S - P2) * e).sum()]; xi += 1
                v = V[p][m].astype(float); S += v; P2 += (v != 0)
            acc[(c, pq, XS[xi])] += [ww.sum(), (ww * (S * S - P2) * e).sum()]
print('P = %d, u = %.2f: exact X_{p0 q0}(c) = 2 E[(rest_X^2 - P2_X) (p0/k)(q0/k)], and deterministic prediction' % (P, u))
for pq in PAIRS:
    p0, q0 = pq; KE = build_p0(4, p0); KO = build_odd((p0, q0)); KOq = build_odd((q0,))
    Qr = Q[(Q != p0) & (Q != q0)].astype(float)
    line = 'p0 q0 = %2d %2d: ' % pq
    for X in XS:
        Qx = Qr[Qr <= X]; D = np.outer(Qx, Qx) * p0 * q0; np.fill_diagonal(D, 0.0); Dm = D[D > 0]; J = np.sqrt(Dm / M); wgt = Dm ** -0.5; same = np.mod(Dm, 4) == 1
        ke = np.where(same, KE['Ks'](J) - KE['Ks'](J / q0), KE['Km'](J) - KE['Km'](J / q0)); ko = np.where(same, KO['Ko4'](J), KO['Ko'](J))
        e = -2 * (wgt * ke).sum(); o = -2 * (wgt * ko).sum()
        x1 = 2 * acc[(1, pq, X)][1] / acc[(1, pq, X)][0]; x3 = 2 * acc[(3, pq, X)][1] / acc[(3, pq, X)][0]
        line += 'X=%d: exact %+.1f/%+.1f (even %+.1f odd %+.1f) pred even %+.1f odd %+.1f | ' % (X, x1, x3, (x1 + x3) / 2, (x1 - x3) / 2, e, o)
    print(line, flush=True)
