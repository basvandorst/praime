"""Exact threshold W*(D) for Lemma Q.

Setting. Periods d_1 < ... < d_k (set D). S_N = span over a field K of the
d_j-periodic sequences restricted to [1, N].  Step s_W = 1 on [1, W], 0 on
[W+1, 2W].  W*(D) = the least W such that s_W is NOT in S_{2W}.

Criterion (derived in PROOF.md). P = lcm_j (x^{d_j} - 1) over K, deg P = Dg.
R = P/(x - 1) (polynomial since x - 1 | P), coefficients r_L, L = 0..Dg-1.
s_W in S_{2W}  iff  2W < Dg  or  r_L = 0 for all L in [Dg - W, W - 1].
Hence W* = min{ W : 2W >= Dg and some r_L != 0 with Dg - W <= L <= W - 1 }
          = ceil( (Dg + 1)/2 + delta ),  delta = min_{r_L != 0} |L - (Dg-1)/2|.

Both over Q (sympy integer polynomials) and over F_2 (GF(2) lcm).
Brute-force check by rank for small sets, both fields.
"""
import sys, json, random, itertools
from functools import reduce
from sympy import Poly, symbols, cyclotomic_poly, lcm, div, GF, ZZ
x = symbols('x')

def poly_Q(D):
    """lcm_j (x^d - 1) over Q as an integer Poly."""
    ms = set()
    for d in D:
        for m in range(1, d + 1):
            if d % m == 0:
                ms.add(m)
    P = Poly(1, x, domain=ZZ)
    for m in sorted(ms):
        P = P * Poly(cyclotomic_poly(m, x), x, domain=ZZ)
    return P

def poly_F2(D):
    P = Poly(1, x, modulus=2)
    for d in D:
        P = lcm(P, Poly(x**d - 1, x, modulus=2))
    return P

def wstar_from_P(P, field):
    Dg = P.degree()
    if field == 'Q':
        R, rem = div(P, Poly(x - 1, x, domain=ZZ))
    else:
        R, rem = div(P, Poly(x + 1, x, modulus=2))
    assert rem.is_zero
    coeffs = R.all_coeffs()[::-1]           # coeffs[L] = r_L
    assert len(coeffs) == Dg
    c = (Dg - 1) / 2.0
    delta = min(abs(L - c) for L, r in enumerate(coeffs) if r != 0)
    import math
    Wst = math.ceil((Dg + 1) / 2.0 + delta - 1e-12)
    # exact integer form: smallest W with 2W >= Dg and exists L in [Dg-W, W-1] with r_L != 0
    W = (Dg + 1) // 2
    while True:
        if 2 * W >= Dg and any(coeffs[L] != 0 for L in range(max(0, Dg - W), min(Dg, W))):
            break
        W += 1
    assert W == Wst, (W, Wst)
    return W, Dg, delta, coeffs

def brute(D, field, Wmax):
    """Smallest W such that s_W not representable on [1, 2W]; also monotonicity data."""
    import numpy as np
    from sympy import Matrix
    rep = []
    for W in range(1, Wmax + 1):
        N = 2 * W
        cols = []
        for d in D:
            for s in range(d):
                cols.append([1 if (n - s) % d == 0 else 0 for n in range(1, N + 1)])
        target = [1] * W + [0] * W
        if field == 'Q':
            A = Matrix(cols).T
            b = Matrix(target)
            ok = A.rank() == A.row_join(b).rank()
        else:
            # Gaussian elimination over F2 with bitmasks
            rows = []
            for col in cols:
                v = 0
                for i, bit in enumerate(col):
                    if bit: v |= 1 << i
                rows.append(v)
            t = 0
            for i, bit in enumerate(target):
                if bit: t |= 1 << i
            # reduce basis
            basis = []
            for v in rows:
                for bv in basis:
                    v = min(v, v ^ bv)
                if v:
                    basis.append(v)
            for bv in sorted(basis, reverse=True):
                t = min(t, t ^ bv)
            ok = (t == 0)
        rep.append(ok)
    first_fail = next((W for W, ok in zip(range(1, Wmax + 1), rep) if not ok), None)
    monotone = all((not rep[i]) <= (not rep[i + 1]) for i in range(len(rep) - 1))  # once failing stays failing
    return first_fail, monotone, rep

if __name__ == '__main__':
    out = {}
    # 1. verify criterion against brute force on small sets, both fields
    sets = [[1],[2],[3],[2,3],[2,4],[3,4],[2,3,4],[2,3,5],[3,5],[4,6],[2,3,4,5],[5,7],[5,6,7],[1,2,3,4,5],[1,2,3,4,5,6],[3,4,5,6,7],[2,3,4,5,6,7,8]]
    ver = []
    for D in sets:
        for field in ('Q', 'F2'):
            P = poly_Q(D) if field == 'Q' else poly_F2(D)
            W, Dg, delta, _ = wstar_from_P(P, field)
            Wmax = sum(D) + 1
            ff, mono, rep = brute(D, field, Wmax)
            ver.append(dict(D=D, field=field, Wstar_criterion=W, brute_first_fail=ff, monotone=mono, degP=Dg, sumd=sum(D), lemmaQ_W0=1+sum(D)))
            print(D, field, 'W*', W, 'brute', ff, 'mono', mono, 'degP', Dg, 'sum d', sum(D), 'W0', 1+sum(D))
    out['verification'] = ver
    # 2. {1..q}
    full = []
    for q in range(1, 41):
        D = list(range(1, q + 1))
        PQ = poly_Q(D); WQ, DgQ, dQ, _ = wstar_from_P(PQ, 'Q')
        P2 = poly_F2(D); W2, Dg2, d2, _ = wstar_from_P(P2, 'F2')
        full.append(dict(q=q, degP=DgQ, degP_F2=Dg2, Wstar_Q=WQ, Wstar_F2=W2, delta_Q=dQ, delta_F2=d2, half=(DgQ+1)/2))
        print('q', q, 'degP', DgQ, Dg2, 'W*_Q', WQ, 'W*_F2', W2, 'delta', dQ, d2, 'W0', 1 + q*(q+1)//2)
    out['full_sets'] = full
    # 3. tails {q-r..q}
    tails = []
    for q in (10, 20, 30, 40):
        for r in (0, 1, 2, 4, 8):
            D = list(range(q - r, q + 1))
            PQ = poly_Q(D); WQ, DgQ, dQ, _ = wstar_from_P(PQ, 'Q')
            P2 = poly_F2(D); W2, Dg2, d2, _ = wstar_from_P(P2, 'F2')
            tails.append(dict(D=D, degP=DgQ, Wstar_Q=WQ, Wstar_F2=W2, sumd=sum(D)))
            print('tail', D[0], D[-1], 'degP', DgQ, 'W*', WQ, W2, 'sum d', sum(D))
    out['tails'] = tails
    # 4. random sets
    random.seed(1)
    rnd = []
    for _ in range(40):
        k = random.randint(2, 6)
        D = sorted(random.sample(range(1, 31), k))
        PQ = poly_Q(D); WQ, DgQ, dQ, _ = wstar_from_P(PQ, 'Q')
        P2 = poly_F2(D); W2, Dg2, d2, _ = wstar_from_P(P2, 'F2')
        rnd.append(dict(D=D, degP=DgQ, Wstar_Q=WQ, Wstar_F2=W2, sumd=sum(D), maxd=max(D)))
        print('rnd', D, 'degP', DgQ, 'W*', WQ, W2, 'sum', sum(D), 'max', max(D))
    out['random'] = rnd
    json.dump(out, open('wstar.json', 'w'), indent=1)
