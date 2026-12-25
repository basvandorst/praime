"""1-d column lemma: sharpness of the lcm.
For a set P of periods, L = lcm(P), M = Z-span of the combs comb_{p,r} (p in P, 0<=r<p) in Z^L.
D_Q(P) = largest D with some f in Q-span, f = 1 on [-D, 0], f = 0 on [1, D] (mod L), 2D+1 <= L.
D_Z(P) = same with f in the Z-span (integer coefficients), checked with sympy's integer solver.
Output: table P, L, phi-type dimension, D_Q, D_Z, example integer combination for D_Z.
"""
import sys, itertools, math
from functools import reduce
import sympy as sp

def combs(P, L):
    cols = []; names = []
    for p in P:
        for r in range(p):
            v = [1 if (y - r) % p == 0 else 0 for y in range(L)]
            cols.append(v); names.append((p, r))
    return sp.Matrix(cols).T, names   # L x ncombs

def feasible(A, names, L, D, integer):
    # unknown coefficient vector c (ncombs); constraints: (A c)[y] = 1 for y in -D..0, 0 for y in 1..D
    rows = []; rhs = []
    for y in range(-D, 1):
        rows.append(list(A.row(y % L))); rhs.append(1)
    for y in range(1, D + 1):
        rows.append(list(A.row(y % L))); rhs.append(0)
    B = sp.Matrix(rows); b = sp.Matrix(rhs)
    if not integer:
        try:
            sol = B.gauss_jordan_solve(b)
            return True, None
        except ValueError:
            return False, None
    # integer: solve B c = b over Z via Smith normal form / sympy diophantine linear system
    from sympy.matrices.normalforms import smith_normal_form
    # use sympy's linsolve over Z: brute via hermite: solve with smith decomposition
    from sympy import ZZ
    from sympy.polys.matrices import DomainMatrix
    dB = DomainMatrix.from_Matrix(B).convert_to(ZZ)
    # Compute solution via sympy's Matrix.diophantine? Not available; implement via smith normal form with transforms
    n = B.shape[1]; m = B.shape[0]
    # augment approach: integer solution exists iff gcd conditions; use a small lattice method: brute force over bounded coefficients if n small, else use sympy's smith_normal_decomp (sympy>=1.13)
    try:
        from sympy.matrices.normalforms import smith_normal_decomp
        S, U, V = smith_normal_decomp(B, domain=ZZ)  # S = U B V
        bb = U * b
        c2 = sp.zeros(n, 1)
        k = min(m, n)
        for i in range(m):
            d = S[i, i] if i < k else 0
            if d == 0:
                if bb[i] != 0: return False, None
            else:
                if bb[i] % d != 0: return False, None
                c2[i] = bb[i] // d
        c = V * c2
        assert B * c == b
        return True, c
    except ImportError:
        return None, None

def Dmax(P):
    L = reduce(lambda a, b: a * b // math.gcd(a, b), P)
    A, names = combs(P, L)
    rankQ = A.rank()
    best = {'Q': -1, 'Z': -1}; ex = None
    for D in range(0, (L - 1) // 2 + 1):
        fq, _ = feasible(A, names, L, D, False)
        if fq: best['Q'] = D
        fz, c = feasible(A, names, L, D, True)
        if fz: best['Z'] = D; ex = c
        if not fq: break
    return L, rankQ, best, names, ex

if __name__ == '__main__':
    sets = [[2], [3], [2, 3], [2, 4], [3, 4], [2, 3, 4], [2, 3, 5], [4, 6], [6, 10, 15], [2, 3, 5, 7], [3, 5], [5, 7]]
    print("P | L | rank(Q-span) | L - rank | D_Q | D_Z | max p - 1 | example (p,r):coef for D_Z")
    for P in sets:
        L, rk, best, names, ex = Dmax(P)
        exs = ''
        if ex is not None:
            exs = ' '.join(f"{names[i]}:{int(ex[i])}" for i in range(len(names)) if ex[i] != 0)
        print(P, L, rk, L - rk, best['Q'], best['Z'], max(P) - 1, '|', exs)
