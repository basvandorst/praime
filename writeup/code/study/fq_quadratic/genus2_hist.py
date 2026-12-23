"""Weighted histogram of (a1, a2) (coefficients of the L-polynomial 1 + a1 T + a2 T^2 + q a1 T^3 + q^2 T^4) over the monic
squarefree quintics h, with the affine reduction of genus2_fast.py (slice c4 = 0, scaling classes c3 = 0 / 1 / nu with weights
q, q(q-1)/2, q(q-1)/2).  From the histogram any family sum sum_h F(a1, a2) follows exactly.  Output: genus2_hist_q.npz with
arrays a1, a2, w (Python-int-safe: w < 2^63).  Usage: genus2_hist.py q1 q2 ...
"""
import sys, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from genus2_fast import chi_tab, nonresidue

def slice_hist(q, c3val):
    ch = chi_tab(q); nu = nonresidue(q); eps = 1 if q % 4 == 1 else q - 1
    N = q**3; idx = np.arange(N)
    c0 = idx % q; c1 = (idx // q) % q; c2 = (idx // q**2) % q
    c3 = np.full(N, c3val, dtype=np.int64); c4 = np.zeros(N, dtype=np.int64)
    co = [c0, c1, c2, c3, c4]
    def pmod(a, b):
        a = a[:]
        while len(a) >= len(b):
            if a[-1] % q:
                f = a[-1] * pow(b[-1], q - 2, q) % q; off = len(a) - len(b)
                for i in range(len(b)): a[off + i] = (a[off + i] - f * b[i]) % q
            a.pop()
        while a and a[-1] == 0: a.pop()
        return a
    sq = np.zeros(N, dtype=bool)
    for i in range(N):
        h = [int(co[k][i]) for k in range(5)] + [1]
        dh = [(k * h[k]) % q for k in range(1, 6)]
        while dh and dh[-1] == 0: dh.pop()
        a, b = h, dh
        while b: a, b = b, pmod(a, b)
        sq[i] = (len(a) == 1)
    s1 = np.zeros(N, dtype=np.int64)
    for t in range(q):
        v = ((((t + co[4]) * t + co[3]) * t + co[2]) * t + co[1]) * t + co[0]
        s1 -= ch[(eps * v) % q]
    s2 = np.zeros(N, dtype=np.int64)
    for a in range(q):
        for b in range(q):
            A = np.ones(N, dtype=np.int64); B = np.zeros(N, dtype=np.int64)
            for k in (4, 3, 2, 1, 0):
                A, B = (A * a + B * b * nu + co[k]) % q, (A * b + B * a) % q
            s2 -= ch[(A * A - nu * B * B) % q]
    a1 = -s1[sq]; a2 = ((s1 * s1 - s2) // 2)[sq]
    return a1, a2

def hist(q):
    nu = nonresidue(q); acc = {}
    for v, w in ((0, q), (1, q * (q - 1) // 2), (nu, q * (q - 1) // 2)):
        a1, a2 = slice_hist(q, v)
        keys, cnt = np.unique(np.stack([a1, a2], 1), axis=0, return_counts=True)
        for (x, y), c in zip(keys, cnt): acc[(int(x), int(y))] = acc.get((int(x), int(y)), 0) + w * int(c)
    return acc

if __name__ == '__main__':
    for q in [int(a) for a in sys.argv[1:]]:
        acc = hist(q)
        tot = sum(acc.values()); assert tot == q**4 * (q - 1), (tot, q**4 * (q - 1))
        ks = sorted(acc)
        np.savez('genus2_hist_%d.npz' % q, a1=np.array([k[0] for k in ks]), a2=np.array([k[1] for k in ks]), w=np.array([acc[k] for k in ks], dtype=np.int64))
        G2 = sum(w * (a1 * a1 - 2 * a2 + 4 * q) for (a1, a2), w in acc.items())    # s_2 = sum alpha^2 = a1^2 - 2 a2 + 4q? check vs genus2_fast
        print('q=%d bins=%d total=%d  check G_2 via hist = %d' % (q, len(ks), tot, G2), flush=True)
