"""Constrained recurrence fit: characteristic polynomial a product of 'pure-weight' factors over F_4 (|alpha| in {4, 2, 1}
times roots of unity), integer coefficients. Accept if the recurrence reproduces all available terms with >= 2 checks."""
import json, sys, itertools
import numpy as np
from numpy.polynomial import polynomial as P
def cyc(n):  # cyclotomic polynomial coefficients (low->high) via sympy
    from sympy import cyclotomic_poly, Poly, symbols
    T = symbols('T'); return [int(c) for c in reversed(Poly(cyclotomic_poly(n, T), T).all_coeffs())]
def scale(coeffs, s):  # roots multiplied by s: p(T/s) * s^deg
    d = len(coeffs) - 1
    return [int(c * s ** (d - i)) for i, c in enumerate(coeffs)]
facs = []
for n in range(1, 13):
    c = cyc(n)
    if len(c) - 1 <= 4:
        facs.append((f'4*z{n}', scale(c, 4))) if n <= 2 else None
        facs.append((f'2*z{n}', scale(c, 2)))
        facs.append((f'1*z{n}', c))
def fits(charpoly, seq):
    m = len(charpoly) - 1
    if m >= len(seq) - 1: return None
    # charpoly low->high: c0 + c1 T + ... + T^m ; recurrence: sum_i c_i s_{n-m+i} = 0
    ok = all(sum(charpoly[i] * seq[n - m + i] for i in range(m + 1)) == 0 for n in range(m, len(seq)))
    return ok
fn, key = sys.argv[1], sys.argv[2]
seq = [r[key] for r in json.load(open(fn))]
maxdeg = int(sys.argv[3]) if len(sys.argv) > 3 else 9
found = []
names = [f[0] for f in facs]; polys = [f[1] for f in facs]
# multisets: each factor multiplicity 0..2 for degree-1 factors, 0..1 otherwise; prune by degree
degs = [len(p) - 1 for p in polys]
def rec(i, cur, deg, chosen):
    if deg > maxdeg: return
    if i == len(polys):
        if deg >= 1 and fits(cur, seq):
            found.append((deg, chosen[:]))
        return
    rec(i + 1, cur, deg, chosen)
    maxm = 2 if degs[i] == 1 else 1
    c = cur
    for mult in range(1, maxm + 1):
        c = [int(v) for v in P.polymul(c, polys[i])]
        chosen.append(names[i])
        rec(i + 1, c, deg + mult * degs[i], chosen)
    for _ in range(maxm): 
        if chosen and chosen[-1] == names[i]: chosen.pop()
rec(0, [1], 0, [])
found.sort()
print(fn, key, 'terms', len(seq), 'fits found', len(found))
for deg, ch in found[:15]:
    print('  degree', deg, 'checks', len(seq) - deg, ch)
