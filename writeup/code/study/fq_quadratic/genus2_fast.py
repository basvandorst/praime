"""Genus-2 family sums with the affine reduction (q != 5).
Monic squarefree quintics h over F_q; invariants: G_m = sum_h s_m(h) (even m) and H_n = sum_h (s_n(h) - s_1(h))^2, also
Q_ab = sum_h s_a s_b for (a,b) in {(1,1), (n,1), (n,n)}, n in {7, 11, 13}.  Both are invariant under t -> t + c (free, c4 -> c4 + 5c)
and t -> lambda t (s_k -> chi(lambda)^k s_k).  Slice: c4 = 0 (exact transversal of translations, factor q).  Scaling preserves the
slice and acts by c3 -> lambda^-2 c3: the sums over c3 in the squares (resp. non-squares) equal (q-1)/2 times the sum over c3 = 1
(resp. c3 = nu); c3 = 0 is summed directly.  Total = q * [ S(c3=0) + (q-1)/2 (S(c3=1) + S(c3=nu)) ].
Check: reproduces genus2_family.log for q = 7..19.  Trace conventions as in genus2_family.py (bug-fixed).
"""
import sys, numpy as np
from sympy import primerange

def chi_tab(q):
    t = np.zeros(q, dtype=np.int64)
    for c in range(1, q): t[c] = 1 if pow(c, (q - 1) // 2, q) == 1 else -1
    return t

def nonresidue(q):
    for c in range(2, q):
        if pow(c, (q - 1) // 2, q) == q - 1: return c

def slice_sums(q, c3val, MMAX, ns):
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
    cc1 = -s1; cc2 = (s1 * s1 - s2) // 2
    s = {1: s1, 2: s2}
    s[3] = -cc1 * s[2] - cc2 * s[1] - 3 * q * cc1
    s[4] = -cc1 * s[3] - cc2 * s[2] - q * cc1 * s[1] - 4 * q * q
    top = max(MMAX, max(ns))
    for k in range(5, top + 1):
        s[k] = -cc1 * s[k - 1] - cc2 * s[k - 2] - q * cc1 * s[k - 3] - q * q * s[k - 4]
    # use Python ints for the big sums
    G = {m: int(sum(int(x) for x in s[m][sq])) for m in range(2, MMAX + 1, 2)}
    Hn = {}; Qn = {}
    for n in ns:
        d = s[n][sq] - s[1][sq]
        Hn[n] = int(sum(int(x) * int(x) for x in d))
        Qn[n] = (int(sum(int(x) * int(y) for x, y in zip(s[n][sq], s[1][sq]))), int(sum(int(x) * int(x) for x in s[n][sq])))
    Q11 = int(sum(int(x) * int(x) for x in s[1][sq]))
    return G, Hn, Qn, Q11, int(sq.sum())

def total(q, MMAX=20, ns=(7, 11, 13)):
    nu = nonresidue(q)
    parts = [slice_sums(q, v, MMAX, ns) for v in (0, 1, nu)]
    w = [q, q * (q - 1) // 2, q * (q - 1) // 2]
    G = {m: sum(wi * p[0][m] for wi, p in zip(w, parts)) for m in range(2, MMAX + 1, 2)}
    H = {n: sum(wi * p[1][n] for wi, p in zip(w, parts)) for n in ns}
    Q = {n: tuple(sum(wi * p[2][n][j] for wi, p in zip(w, parts)) for j in (0, 1)) for n in ns}
    Q11 = sum(wi * p[3] for wi, p in zip(w, parts))
    cnt = sum(wi * p[4] for wi, p in zip(w, parts))
    return G, H, Q, Q11, cnt

if __name__ == '__main__':
    qs = [int(a) for a in sys.argv[1:]] or [p for p in primerange(3, 44) if p != 5]
    for q in qs:
        G, H, Q, Q11, cnt = total(q)
        assert cnt == q**4 * (q - 1), (cnt, q**4 * (q - 1))
        print('q=%2d #=%d G_m(even m<=20)=%s H_n(n=7,11,13)=%s Q_n1,Q_nn=%s Q_11=%d' % (q, cnt, [G[m] for m in range(2, 21, 2)], [H[n] for n in (7, 11, 13)], [Q[n] for n in (7, 11, 13)], Q11), flush=True)
