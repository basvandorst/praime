"""Exact V'(q; n, d) for n+2 <= d from the dual side, without enumerating g.
Inputs: W(i) = sum over ALL monic h of degree i of [T_h^2 - I_n(h)], T_h = sum over irreducible f of degree n of (f/h),
for i = 0..n-1 (W(0) = I(I-1)).  By reciprocity sum_{f != f'} c_i(ff') = W(i) (the reciprocity signs square to 1).
c*_j = sum_{i<=j} c_i (L = (1-u) L*), functional equation c*_{2n-2-j} = q^{n-1-j} c*_j (per pair, hence for the sums).
off(n, d) = sum_k (k+1) [C(d-2nk) - q C(d-2nk-2)],  C(j) = sum_{pairs} c_j = C*(j) - C*(j-1).
D(n, d) = I * A(d), A(d) = #squarefree monic of degree d coprime to a fixed irreducible f of degree n:
A(d) = Sq(d) - A(d-n), Sq(0) = 1, Sq(1) = q, Sq(d) = q^d - q^(d-1).
V' = 1 + off / D.  Must reproduce the enumerated values exactly.
"""
import sys
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics
from fractions import Fraction

def main(q, n, dmax):
    irr = irreducibles(n, q); I = len(irr)
    W = {0: I * (I - 1)}
    for i in range(1, n):
        tot = 0
        for h in monics(i, q):
            T = 0; cnt = 0
            for f in irr:
                j = jacobi(f, h, q)
                if j: T += j; cnt += 1
            tot += T * T - cnt
        W[i] = tot
    print('q = %d, n = %d, I = %d; W(i) = %s' % (q, n, I, [W[i] for i in range(n)]), flush=True)
    def Cstar(j):
        if j < 0: return 0
        if j > 2 * n - 2: return 0
        if j <= n - 1: return sum(W[i] for i in range(j + 1))
        return q ** (j - (n - 1)) * Cstar(2 * n - 2 - j)
    def C(j):
        if j < 0 or j > 2 * n - 1: return 0
        return Cstar(j) - Cstar(j - 1)
    def Sq(d): return 1 if d == 0 else (q if d == 1 else q**d - q**(d - 1))
    A = {}
    for d in range(0, dmax + 1):
        A[d] = Sq(d) - (A[d - n] if d - n >= 0 else 0)
    print('%3s %3s %14s %12s %10s' % ('n', 'd', "V' exact", "V' float", 'V (raw)'))
    for d in range(n + 2, dmax + 1):
        off = 0; k = 0
        while d - 2 * n * k >= 0:
            off += (k + 1) * (C(d - 2 * n * k) - q * C(d - 2 * n * k - 2)); k += 1
        D = I * A[d]
        Vp = 1 + Fraction(off, D)
        V = Fraction(D + off, I * Sq(d))
        print('%3d %3d %14s %12.6f %10.6f' % (n, d, str(Vp) if Vp.denominator < 10**7 else '-', float(Vp), float(V)), flush=True)

if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
