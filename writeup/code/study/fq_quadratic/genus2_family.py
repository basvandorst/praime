"""Genus-2 family: squarefree monic quintics h over F_q, curve y^2 = eps h (eps = (-1)^((q-1)/2) so that L(u, chi_h) = P_C(u)).
P(u) = 1 + c1 u + c2 u^2 + q c1 u^3 + q^2 u^4,  s_k = sum of the 4 Frobenius eigenvalues^k,  c1 = -s_1, c2 = (s_1^2 - s_2)/2,
s_1 = -sum_{t in F_q} chi_q(eps h(t)),  s_2 = -sum_{t in F_{q^2}} chi_{q^2}(eps h(t)),  chi_{q^2}(a + b x) = chi_q(a^2 - nu b^2).
Newton: s_3 = -c1 s_2 - c2 s_1 - 3 q c1;  s_4 = -c1 s_3 - c2 s_2 - q c1 s_1 - 4 q^2;  s_k = -c1 s_{k-1} - c2 s_{k-2} - q c1 s_{k-3} - q^2 s_{k-4}.
Outputs: family sums G_m(q) = sum_h s_m(h) for m <= 20, #h, and for q = 3 the check
  W_5(3, n=7) = sum_{sqfree quintic} [(s_7 - s_1)^2/49 - I] + q sum_{sqfree cubic} [T_r^2 - I] (h = l^2 r) + (other non-squarefree: T = 0 or I) ... computed directly below by brute force instead.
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

def genus2(q, MMAX):
    ch = chi_tab(q); nu = nonresidue(q); eps = 1 if q % 4 == 1 else q - 1
    # all monic quintics: coefficients c0..c4 via mixed radix
    N = q**5
    idx = np.arange(N)
    co = [(idx // q**k) % q for k in range(5)]   # c_k
    # squarefree test: gcd(h, h') == 1 via resultant is heavy; use the discriminant-free route: h squarefree iff no repeated root over the algebraic closure.
    # Cheap alternative: h is squarefree iff for all t in F_{q^2}... not sufficient (repeated roots may lie in higher extensions).
    # Use sympy-free polynomial gcd in Python for each h once (N <= 371293: acceptable).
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
    # s_1: sum over t in F_q
    s1 = np.zeros(N, dtype=np.int64)
    for t in range(q):
        v = ((((t + co[4]) * t + co[3]) * t + co[2]) * t + co[1]) * t + co[0]
        s1 -= ch[(eps * v) % q]
    # s_2: sum over t = a + b x in F_{q^2}, x^2 = nu.  Evaluate h(t) = A + B x with integer arithmetic mod q.
    s2 = np.zeros(N, dtype=np.int64)
    for a in range(q):
        for b in range(q):
            A = np.ones(N, dtype=np.int64); B = np.zeros(N, dtype=np.int64)   # start with leading coefficient 1
            for k in (4, 3, 2, 1, 0):
                # (A + Bx)(a + bx) = (Aa + B b nu) + (Ab + Ba) x ; then + c_k
                A, B = (A * a + B * b * nu + co[k]) % q, (A * b + B * a) % q
            s2 -= ch[(A * A - nu * B * B) % q]   # eps is a square in F_{q^2}: no twist
    c1 = -s1; c2 = (s1 * s1 - s2) // 2
    assert np.all((s1 * s1 - s2) % 2 == 0)
    s = {1: s1, 2: s2}
    s[3] = -c1 * s[2] - c2 * s[1] - 3 * q * c1
    s[4] = -c1 * s[3] - c2 * s[2] - q * c1 * s[1] - 4 * q * q
    for k in range(5, MMAX + 1):
        s[k] = -c1 * s[k - 1] - c2 * s[k - 2] - q * c1 * s[k - 3] - q * q * s[k - 4]
    G = {m: int(s[m][sq].sum()) for m in range(1, MMAX + 1)}
    return G, int(sq.sum()), s, sq

if __name__ == '__main__':
    MMAX = 20
    for q in [int(a) for a in sys.argv[1:]] if len(sys.argv) > 1 else primerange(3, 20):
        G, cnt, s, sq = genus2(q, MMAX)
        print('q=%2d #sqfree quintics=%d  G_m (m=1..%d): %s' % (q, cnt, MMAX, [G[m] for m in range(1, MMAX + 1)]), flush=True)
        if q == 3:
            # Weil check: |s_1| <= 4 sqrt(q)
            assert np.all(np.abs(s[1][sq]) <= 4 * 3**0.5 + 1e-9)
            # trace-formula check of W_5 at n = 7: sum over squarefree quintics of (s_7 - s_1)^2 / 49 = sum T_h^2 over squarefree quintics
            val = int(((s[7] - s[1])[sq] ** 2).sum()) // 49
            print('q=3: sum over squarefree quintics of T_h^2 (n = 7) from traces = %d  (compare with direct Jacobi computation in genus2_check.py)' % val, flush=True)
