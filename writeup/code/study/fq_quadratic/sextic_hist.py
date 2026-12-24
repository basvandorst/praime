"""Weighted histogram of (a1, a2) over monic squarefree SEXTICS r over F_q (curves y^2 = r, genus 2, two rational points at infinity),
affine reduction: translation slice c5 = 0 (weight q); scaling t -> lambda t acts on the slice by c4 -> lambda^-2 c4, so the sum over
c4 in squares (resp. non-squares) = (q-1)/2 times the sum over c4 = 1 (resp. nu); c4 = 0 summed directly.
a1 = -(sum of Frobenius eigenvalues) = #C(F_q) - q - 1 with #C(F_q) = 2 + sum_x (1 + chi(r(x))) ; s2 = q^2 + 1 - #C(F_{q^2}); a2 = (a1^2 - s2)/2.
Output sextic_hist_q.npz (a1, a2, w).  Usage: sextic_hist.py q1 q2 ...   (N = q^4 per slice; q <= 31 in minutes)
"""
import sys, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from genus2_fast import chi_tab, nonresidue

def slice_hist(q, c4val):
    ch = chi_tab(q); nu = nonresidue(q)
    N = q**4; idx = np.arange(N)
    co = [idx % q, (idx // q) % q, (idx // q**2) % q, (idx // q**3) % q, np.full(N, c4val, dtype=np.int64), np.full(N, _C5, dtype=np.int64)]
    # squarefree test: gcd(r, r') == 1, done per element with Python ints (q^4 elements)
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
        r = [int(co[k][i]) for k in range(6)] + [1]
        dr = [(k * r[k]) % q for k in range(1, 7)]
        while dr and dr[-1] == 0: dr.pop()
        a, b = r, dr
        while b: a, b = b, pmod(a, b)
        sq[i] = (len(a) == 1)
    # #C(F_q) = 2 + q + sum_x chi(r(x))
    S1 = np.zeros(N, dtype=np.int64)
    for t in range(q):
        v = np.ones(N, dtype=np.int64)
        for k in (5, 4, 3, 2, 1, 0): v = (v * t + co[k]) % q
        S1 += ch[v]
    # #C(F_{q^2}) = 2 + q^2 + sum_{x in F_{q^2}} chi_2(r(x)), chi_2(w) = chi(Norm w) for w in F_{q^2} = F_q(sqrt nu)
    S2 = np.zeros(N, dtype=np.int64)
    for a in range(q):
        for b in range(q):
            A = np.ones(N, dtype=np.int64); B = np.zeros(N, dtype=np.int64)
            for k in (5, 4, 3, 2, 1, 0):
                A, B = (A * a + B * b * nu + co[k]) % q, (A * b + B * a) % q
            S2 += ch[(A * A - nu * B * B) % q]
    n1 = 2 + q + S1; n2 = 2 + q * q + S2
    a1 = n1 - q - 1; s2 = q * q + 1 - n2; a2 = (a1 * a1 - s2) // 2
    assert np.all((a1 * a1 - s2) % 2 == 0)
    return a1[sq], a2[sq]

def slice_hist3(q, c4val):
    """char 3: enumerate c0..c3, c5 freely (q^5) with c4 fixed; weight 1."""
    out1, out2 = [], []
    for c5 in range(q):
        global _C5; _C5 = c5
        a1, a2 = slice_hist(q, c4val); out1.append(a1); out2.append(a2)
    return np.concatenate(out1), np.concatenate(out2)
_C5 = 0
def hist(q):
    nu = nonresidue(q); acc = {}
    plan = ((0, q), (1, q * (q - 1) // 2), (nu, q * (q - 1) // 2)) if q != 3 else [(v, 1) for v in range(q)]   # char 3: x -> x + c fixes c5 (6c = 0); no slice, run all c4 with c5 below
    for v, w in plan:
        a1, a2 = slice_hist(q, v) if q != 3 else slice_hist3(q, v)
        keys, cnt = np.unique(np.stack([a1, a2], 1), axis=0, return_counts=True)
        for (x, y), c in zip(keys, cnt): acc[(int(x), int(y))] = acc.get((int(x), int(y)), 0) + w * int(c)
    return acc

if __name__ == '__main__':
    for q in [int(a) for a in sys.argv[1:]]:
        acc = hist(q); tot = sum(acc.values())
        assert tot == q**6 - q**5, (tot, q**6 - q**5)
        ks = sorted(acc)
        np.savez('sextic_hist_%d.npz' % q, a1=np.array([k[0] for k in ks]), a2=np.array([k[1] for k in ks]), w=np.array([acc[k] for k in ks], dtype=np.int64))
        print('q=%d bins=%d total=%d  sum w*a1 = %d  sum w*(a1^2-2a2) = %d' % (q, len(ks), tot, sum(w * k[0] for k, w in acc.items()), sum(w * (k[0]**2 - 2 * k[1]) for k, w in acc.items())), flush=True)
