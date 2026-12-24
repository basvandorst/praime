# Pi(7,d) for d = 3..6 from point counts of y^2 = g (elliptic for d = 3, 4; genus 2 for d = 5, 6), then Pi(7,7) by the FE recursion (Theorem 2 of KNOTS 9ee).
# Curve convention: chi(P) = (g/P); S differs from the (f/g) convention by a global sign only, irrelevant for Pi.
import sys, time, numpy as np
from fractions import Fraction
n = 7
def legendre(q):
    t = np.zeros(q, dtype=np.int64); t[(np.arange(1, q) ** 2) % q] = 1
    return np.where(np.arange(q) == 0, 0, 2 * t - 1)
def nonresidue(q):
    L = legendre(q); return int(np.nonzero(L == -1)[0][0])
def power_sum7_genus1(a, q):   # alpha^7 + conj, alpha + conj = a, alpha conj = q
    return a ** 7 - 7 * q * a ** 5 + 14 * q * q * a ** 3 - 7 * q ** 3 * a
def power_sums_genus2(s1, s2, q, kmax):   # roots of P(u) = 1 - s1 u + e2 u^2 - q s1 u^3 + q^2 u^4 ; Newton
    e1 = s1; e2 = (s1 * s1 - s2) // 2; e3 = q * e1; e4 = q * q
    e = [1, e1, e2, e3, e4]; s = [None, s1, s2]
    for k in range(3, kmax + 1):
        # s_k = e1 s_{k-1} - e2 s_{k-2} + e3 s_{k-3} - e4 s_{k-4}  (+ (-1)^{k-1} k e_k for k <= 4)
        val = e1 * s[k - 1] - e2 * s[k - 2] + (e3 * s[k - 3] if k - 3 >= 1 else 0) - (e4 * s[k - 4] if k - 4 >= 1 else 0)
        if k == 3: val += 3 * e3
        if k == 4: val -= 4 * e4
        s.append(val)
    return s
def family_sums(q, d, chunk_coeff=True):
    """Return (sum over squarefree monic g of degree d of S_g(7)^2 ,  #g) using point counts."""
    L = legendre(q); nu = nonresidue(q); I7 = (q ** 7 - q) // 7
    # F_{q^2} elements: (x, y) = x + y r, r^2 = nu. chi2(z) = chi_q(x^2 - nu y^2)
    X2, Y2 = np.meshgrid(np.arange(q), np.arange(q), indexing='ij'); X2 = X2.ravel(); Y2 = Y2.ravel()
    N2 = (X2 * X2 - nu * Y2 * Y2) % q; CHI2 = L[N2]
    total = 0; count = 0
    # enumerate monic g = x^d + c_{d-1} x^{d-1} + ... + c_0 ; chunk over c_{d-1}
    base = np.arange(q, dtype=np.int64); grids = np.meshgrid(*([base] * (d - 1)), indexing='ij'); low = [g.ravel() for g in grids]   # c_{d-2} ... c_0
    m = low[0].size
    # squares of irreducible cubics (only for d = 6): exclude explicitly
    sqcubes = set()
    if d == 6:
        for b in range(q):
            for c in range(q):
                for dd in range(q):
                    # h = x^3 + b x^2 + c x + dd irreducible iff no root in F_q
                    if all((x ** 3 + b * x * x + c * x + dd) % q for x in range(q)):
                        # h^2 coefficients: x^6 + 2b x^5 + (b^2 + 2c) x^4 + (2bc + 2dd) x^3 + (c^2 + 2b dd) x^2 + 2c dd x + dd^2
                        sqcubes.add(((2 * b) % q, (b * b + 2 * c) % q, (2 * b * c + 2 * dd) % q, (c * c + 2 * b * dd) % q, (2 * c * dd) % q, (dd * dd) % q))
    for top in range(q):
        co = [np.full(m, top, dtype=np.int64)] + low      # c_{d-1}, c_{d-2}, ..., c_0
        # evaluate g and g' over F_q
        sumchi1 = np.zeros(m, dtype=np.int64); bad = np.zeros(m, dtype=bool)
        for c in range(q):
            v = np.ones(m, dtype=np.int64); dv = np.zeros(m, dtype=np.int64)
            for x in co:
                dv = (dv * c + v) % q; v = (v * c + x) % q
            sumchi1 += L[v]; bad |= (v == 0) & (dv == 0)
        # over F_{q^2}
        sumchi2 = np.zeros(m, dtype=np.int64)
        for cx, cy in zip(X2, Y2):
            vx = np.ones(m, dtype=np.int64); vy = np.zeros(m, dtype=np.int64); dx = np.zeros(m, dtype=np.int64); dy = np.zeros(m, dtype=np.int64)
            for x in co:
                ndx = (dx * cx + nu * dy * cy + vx) % q; ndy = (dx * cy + dy * cx + vy) % q
                nvx = (vx * cx + nu * vy * cy + x) % q; nvy = (vx * cy + vy * cx) % q
                vx, vy, dx, dy = nvx, nvy, ndx, ndy
            nrm = (vx * vx - nu * vy * vy) % q; sumchi2 += L[nrm]; bad |= (vx == 0) & (vy == 0) & (dx == 0) & (dy == 0)
        if d == 6 and sqcubes:
            tup = np.stack(co, axis=1)
            for t in sqcubes:
                if t[0] == top: bad |= np.all(tup == np.array(t), axis=1)
        good = ~bad; count += int(good.sum())
        s1c = sumchi1[good].astype(object); s2c = sumchi2[good].astype(object)
        if d in (3, 4):
            a = (-s1c) if d == 3 else (-1 - s1c)           # trace: N1 = q + 1 - a ; N1 = q + 1 + sumchi (+1 extra for monic quartic)
            ps7 = power_sum7_genus1(a, q)
            S7 = (-ps7 - (1 if d == 4 else 0) - s1c)        # 7 S = -(alpha^7 + conj) - [trivial zero] - c_g, c_g = sum_c chi(g(c)) = s1c
        else:
            inf1 = 1 if d == 5 else 2; inf2 = 1 if d == 5 else 2
            N1 = q + inf1 + s1c; N2 = q * q + inf2 + s2c
            s1 = q + 1 - N1; s2 = q * q + 1 - N2
            s = power_sums_genus2(s1, s2, q, 7); ps7 = s[7]
            S7 = (-ps7 - (1 if d == 6 else 0) - s1c)
        # all entries must be divisible by 7
        rem = np.array([int(x) % 7 for x in S7]); assert np.all(rem == 0), 'non-integer S at d=%d' % d
        total += sum(int(x) ** 2 for x in S7) // 49
    return total, count
if __name__ == '__main__':
    qs = [int(a) for a in sys.argv[1:]] or [3]
    for q in qs:
        t0 = time.time(); I = (q ** 7 - q) // 7; Pi = {0: I * I - I, 1: -q * I, 2: -(q * q - q) * I}
        for d in (3, 4, 5, 6):
            tot, cnt = family_sums(q, d); assert cnt == (q - 1) * q ** (d - 1), (cnt, d)
            Pi[d] = tot - cnt * I
            print('q=%d d=%d Pi=%d  (%.0fs)' % (q, d, Pi[d], time.time() - t0), flush=True)
        A = lambda dd: sum(q ** i * Pi[dd - 2 * i] for i in range(0, dd // 2 + 1)); W = lambda j: sum(A(dd) for dd in range(0, j + 1))
        Pi[7] = (q - 1) * W(4) - A(5) - A(6)
        ng = (q - 1) * q ** 6; ku = Fraction(Pi[7] * q ** 7, ng * I * (I - 1))
        print('RESULT q=%d Pi(7,3..7)=%s ku=%s=%.6f f=%.6f q*f=%.4f  ratio Pi4/Pi3=%s' % (q, [Pi[d] for d in (3, 4, 5, 6, 7)], ku, float(ku), 1 + float(ku), q * (1 + float(ku)), Fraction(Pi[4], Pi[3])), flush=True)
