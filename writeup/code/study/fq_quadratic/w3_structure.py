"""Structure of W_3 for prime n (odd, so T_h = -(a_n(h) - a_1(h))/n for squarefree cubic h, where
a_m(h) = alpha^m + conj(alpha)^m are the Frobenius trace powers of the elliptic curve y^2 = h(t); non-squarefree
cubics give T = 0).  Claim to check: W_3 + q^3 I_n = (1/n^2) sum over squarefree monic cubics h of (a_n - a_1)^2.
Also: the moments M_k = sum over squarefree monic cubics h of a_1(h)^k for k = 2, 4, 6, 8, 10 (a_1 = q + 1 - #E(F_q)
with #E counting the affine points of y^2 = h plus one point at infinity), to look for Birch-type closed forms.
a_n from a_1 by the recursion a_{m+1} = a_1 a_m - q a_{m-1}, a_0 = 2.
"""
import sys
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, pgcd, deriv, deg

def chi2(c, q): return 0 if c % q == 0 else (1 if pow(c, (q - 1) // 2, q) == 1 else -1)

def a1(h, q):
    # #affine points of y^2 = h(t): sum_t (1 + chi2(h(t)));  #E = that + 1;  a_1 = q + 1 - #E = -sum_t chi2(h(t))
    s = 0
    for t in range(q):
        v = 0
        for c in reversed(h): v = (v * t + c) % q
        s += chi2(v, q)
    return -s if q % 4 == 1 else s   # trace of the twist by (-1)^((q-1)/2): L(u, chi_h) = 1 - a_1 u + q u^2

def a_m(a, m, q):
    x0, x1 = 2, a
    for _ in range(m - 1): x0, x1 = x1, a * x1 - q * x0
    return x1 if m >= 1 else 2

def main(q, n):
    irr = irreducibles(n, q); I = len(irr)
    W3 = 0; S = 0; M = {k: 0 for k in (2, 4, 6, 8, 10)}; nsq = 0
    for h in monics(3, q):
        T = sum(jacobi(f, h, q) for f in irr)
        W3 += T * T - I
        if deg(pgcd(h, deriv(h, q), q)) == 0:
            nsq += 1; a = a1(h, q)
            for k in M: M[k] += a ** k
            S += (a_m(a, n, q) - a) ** 2
            # cross-check T against the trace formula for prime n
            assert n * T == -(a_m(a, n, q) - a), (h, T, a)
    print('q=%d n=%d I=%d  W3=%d  W3+q^3 I=%d  (1/n^2) sum (a_n - a_1)^2 = %s  sqfree cubics %d  moments %s'
          % (q, n, I, W3, W3 + q**3 * I, S / n**2, nsq, M), flush=True)

if __name__ == '__main__':
    for q in (3, 5, 7, 11):
        for n in (3, 5, 7):
            if q**n > 2 * 10**5: continue
            main(q, n)
