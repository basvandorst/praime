"""Quartic family sums B_m(q) = sum over squarefree monic quartics h of b_m(h), b from L(u,chi_h) = (1-u)(1 - b u + q u^2).
Expect B_m = q * A_m (same normalised moments as the cubic family, section 10/11).  Primes 3..19, m <= 20 (even).
Then: non-squarefree quartics' contribution to W_4 (T_h = T_rad(h), n >= 3): h = l^2 m (m sqfree quadratic coprime to l), l^2 l'^2, l^4, l^3 l', l^2 m1 m2.
For odd n: T_a = T_ab = T_P = 0 (section 9), so every non-squarefree quartic has T_h = 0 except rad(h) of degree 1 or 2 ... all give T = 0.  Hence
W_4 = sum_{sqfree quartic} (b_n - b_1)^2 / n^2 - q^4 I_n   for odd prime n >= 5.   Checked against w4_structure.log values.
"""
from sympy import primerange, Rational
import sys
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from am_sums import family

def chi2tab(q): return [0] + [1 if pow(c, (q - 1) // 2, q) == 1 else -1 for c in range(1, q)]

def quartic_family(q, mmax):
    ch = chi2tab(q); B = [0] * (mmax + 1); cnt = 0
    def pmod(a, b):
        a = a[:]
        while len(a) >= len(b):
            if a[-1] % q:
                f = a[-1] * pow(b[-1], q - 2, q) % q; off = len(a) - len(b)
                for i in range(len(b)): a[off + i] = (a[off + i] - f * b[i]) % q
            a.pop()
        while a and a[-1] == 0: a.pop()
        return a
    def sqfree(h):
        dh = [(i * h[i]) % q for i in range(1, len(h))]
        while dh and dh[-1] == 0: dh.pop()
        a, b = h[:], dh
        while b: a, b = b, pmod(a, b)
        return len(a) == 1
    for e in range(q):
        for b3 in range(q):
            for c in range(q):
                for d in range(q):
                    h = [d, c, b3, e, 1]
                    if not sqfree(h): continue
                    cnt += 1
                    S = sum(ch[(((t + e) * t + b3) * t * t + c * t + d) % q] for t in range(q))
                    bb = -1 - S
                    x0, x1 = 2, bb; B[0] += 2; B[1] += bb
                    for m in range(2, mmax + 1):
                        x0, x1 = x1, bb * x1 - q * x0; B[m] += x1
    return B, cnt

if __name__ == '__main__':
    ok = True
    for q in primerange(3, 20):
        A = family(q, 20); B, cnt = quartic_family(q, 20)
        same = all(B[m] == q * A[m] for m in range(2, 21, 2))
        ok &= same
        print('q=%2d  #quartics=%d  B_m == q A_m for even m <= 20: %s   (B_2, B_4 = %d, %d; q A_2, q A_4 = %d, %d)' % (q, cnt, same, B[2], B[4], q * A[2], q * A[4]), flush=True)
    print('PASS' if ok else 'FAIL')
