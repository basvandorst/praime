"""Cyclotomic-recurrence characterisation of the 1-d column lemma.
Span of combs with periods in P = solutions of the recurrence with characteristic polynomial
Phi(T) = prod_{d in D(P)} Phi_d(T), D(P) = divisors of elements of P, r = deg Phi = rank.
f = step s on [-D, D] forces, for every y0 in [r - D, D] ∩ [0, r], the tail sum T(y0) = sum_{j >= y0} phi_j = 0.
D_rec = largest D with all those tail sums zero (D_rec = -1 if none). Compare with brute force (combs1d.py).
Also: T(r) = phi_r = Phi(0) != 0, so D <= r - 1 always (proved).
"""
import sympy as sp, math
from functools import reduce
T = sp.symbols('T')
def divisors(n): return [d for d in range(1, n + 1) if n % d == 0]
def analyse(P):
    D_P = sorted(set(d for p in P for d in divisors(p)))
    Phi = sp.prod([sp.cyclotomic_poly(d, T) for d in D_P])
    Phi = sp.Poly(sp.expand(Phi), T)
    coeffs = Phi.all_coeffs()  # phi_0 .. phi_r (phi_0 leading)
    r = Phi.degree()
    tails = [sum(coeffs[y0:]) for y0 in range(r + 1)]   # T(y0) = sum_{j>=y0} phi_j
    Drec = -1
    for D in range(0, r):
        ok = all(tails[y0] == 0 for y0 in range(max(r - D, 0), min(D, r) + 1))
        if ok: Drec = D
        else: break
    return r, Drec, coeffs, tails
sets = [[2], [3], [2, 3], [2, 4], [3, 4], [2, 3, 4], [2, 3, 5], [4, 6], [6, 10, 15], [2, 3, 5, 7], [3, 5], [5, 7], [7], [8], [9], [12], [2,3,5,7,11], [30], [10, 15]]
print("P | r=rank | D_rec | (r-1)//2 | r-1 | sum p | Phi(0)")
for P in sets:
    r, Drec, c, tails = analyse(P)
    print(P, r, Drec, (r - 1) // 2, r - 1, sum(P), c[-1])
