#!/usr/bin/env python3
"""Referee of Theorem L (h110): own brute force of the column lemma over Z and Q,
recurrence prediction floor((r-1)/2), middle coefficients of Psi, bounded-coefficient adversary."""
import itertools, math, json
from functools import reduce
from sympy import cyclotomic_poly, Poly, symbols, divisors, totient
T = symbols('T')

def lcm(a, b): return a * b // math.gcd(a, b)

def comb_matrix(P, ys):
    """rows = window points y in ys, columns = combs (p, r)."""
    cols = [(p, r) for p in P for r in range(p)]
    B = [[1 if (y - r) % p == 0 else 0 for (p, r) in cols] for y in ys]
    return B, cols

def rank_q(M):
    from fractions import Fraction
    M = [[Fraction(v) for v in row] for row in M]; rk = 0; rows = len(M); ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = next((r for r in range(rk, rows) if M[r][c] != 0), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]
        for r in range(rows):
            if r != rk and M[r][c] != 0:
                f = M[r][c] / M[rk][c]; M[r] = [a - f * b for a, b in zip(M[r], M[rk])]
        rk += 1
    return rk

def feasible_q(B, b):
    return rank_q(B) == rank_q([row + [v] for row, v in zip(B, b)])

def hnf_columns(B):
    """column-style Hermite normal form by unimodular column ops; returns lower-triangular-ish list of pivot columns."""
    m = len(B); n = len(B[0]); A = [list(col) for col in zip(*B)]  # columns
    piv_cols = []; r = 0
    for i in range(m):
        # gather columns r.. with nonzero entry i
        while True:
            nz = [j for j in range(r, n) if A[j][i] != 0]
            if len(nz) <= 1: break
            j0 = min(nz, key=lambda j: abs(A[j][i]))
            for j in nz:
                if j != j0:
                    q = A[j][i] // A[j0][i]
                    A[j] = [a - q * b for a, b in zip(A[j], A[j0])]
        nz = [j for j in range(r, n) if A[j][i] != 0]
        if nz:
            j0 = nz[0]; A[r], A[j0] = A[j0], A[r]
            if A[r][i] < 0: A[r] = [-a for a in A[r]]
            piv_cols.append((i, r)); r += 1
            if r == n: break
    return A, piv_cols

def feasible_z(B, b):
    """is b an integer combination of the columns of B? reduce b against the HNF."""
    A, piv = hnf_columns(B)
    v = list(b)
    for (i, j) in piv:
        if v[i] % A[j][i] != 0: return False
        q = v[i] // A[j][i]; v = [a - q * c for a, c in zip(v, A[j])]
    return all(x == 0 for x in v)

def dmax(P, maxD=12):
    best_q = best_z = -1
    for D in range(0, maxD + 1):
        ys = list(range(-D, D + 1)); B, cols = comb_matrix(P, ys)
        b = [1 if y <= 0 else 0 for y in ys]
        fq = feasible_q(B, b); fz = feasible_z(B, b) if fq else False
        if fq: best_q = D
        if fz: best_z = D
        if not fq: break
    return best_q, best_z

def rank_and_psi(P):
    D = sorted({d for p in P for d in divisors(p)})
    r = sum(int(totient(d)) for d in D)
    Psi = Poly(1, T)
    for d in D:
        if d > 1: Psi = Psi * Poly(cyclotomic_poly(d, T), T)
    coeffs = Psi.all_coeffs()  # highest first; psi_k = coeff of T^(r-1-k)
    # predicted D_max: largest D with psi_k == 0 for all k in [r-D-1, D-1] (vacuous when 2D+1 <= r)
    pred = 0
    for Dd in range(0, r + 1):
        lo, hi = r - Dd - 1, Dd - 1
        ok = all(coeffs[k] == 0 for k in range(max(lo, 0), min(hi, r - 2) + 1)) if lo <= hi else True
        if ok: pred = Dd
        else: break
    return r, coeffs, pred

results = []
sets = [(2,), (3,), (4,), (2,3), (4,6), (2,9), (3,4), (2,3,5), (6,9), (4,9), (5,8), (8,9), (6,8), (2,5,7), (3,5,7), (7,9)]
for P in sets:
    r, coeffs, pred = rank_and_psi(P)
    dq, dz = dmax(P)
    results.append(dict(P=P, lcm=reduce(lcm, P), r=r, pred_recurrence=pred, floor_r_minus1_over2=(r - 1) // 2, Dmax_Q=dq, Dmax_Z=dz,
                        middle_coeffs=[int(c) for c in coeffs[(r - 1) // 2 - 1:(r - 1) // 2 + 2]] if r >= 3 else [int(c) for c in coeffs],
                        bound_C2_D_le_r_minus_1=(dq <= r - 1)))
# search all period sets of size <= 3 with periods <= 12 for a vanishing middle coefficient of Psi
zero_middle = []
for k in (1, 2, 3):
    for P in itertools.combinations(range(2, 13), k):
        r, coeffs, pred = rank_and_psi(P)
        if pred != (r - 1) // 2: zero_middle.append((P, r, pred))
# bounded-coefficient adversary for {2,3} and {4,6}: coefficients in [-3,3], window D = floor((r-1)/2)+1 must be infeasible
adv = {}
for P in [(2, 3), (4, 6)]:
    r, _, _ = rank_and_psi(P); D = (r - 1) // 2 + 1
    ys = list(range(-D, D + 1)); B, cols = comb_matrix(P, ys); b = [1 if y <= 0 else 0 for y in ys]
    found = None; n = len(cols)
    if n <= 6:
        for c in itertools.product(range(-3, 4), repeat=n):
            if all(sum(ci * Bi for ci, Bi in zip(c, row)) == bv for row, bv in zip(B, b)): found = c; break
        adv[str(P)] = dict(D_tested=D, combs=n, found=found, enumerated=7 ** n)
    else:
        adv[str(P)] = dict(D_tested=D, combs=n, note='exact Z-solve used instead (HNF), infeasible', feasible_Z=feasible_z(B, b))
out = dict(table=results, sets_with_pred_ne_floor=zero_middle, adversary=adv)
print(json.dumps(out, indent=1, default=str))
json.dump(out, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH114/refL.json', 'w'), default=str)
