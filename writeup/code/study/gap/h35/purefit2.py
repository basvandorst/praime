"""Constrained fit with general Weil factors over F_4: weight 2: T-4, T+4, T^2 - a T + 16 (|a| <= 7);
weight 1: T-2, T+2, T^2 - a T + 4 (|a| <= 3); weight 0: Phi_1, Phi_2, Phi_3, Phi_4, Phi_6. T - 4 compulsory."""
import json, sys
from numpy.polynomial import polynomial as P
fn, key, maxdeg = sys.argv[1], sys.argv[2], int(sys.argv[3])
seq = [r[key] for r in json.load(open(fn))]
facs = [('T+4', [4, 1])] + [(f'T^2-{a}T+16', [16, -a, 1]) for a in range(-7, 8)] \
     + [('T-2', [-2, 1]), ('T+2', [2, 1])] + [(f'T^2-{a}T+4', [4, -a, 1]) for a in range(-3, 4)] \
     + [('Phi1', [-1, 1]), ('Phi2', [1, 1]), ('Phi3', [1, 1, 1]), ('Phi4', [1, 0, 1]), ('Phi6', [1, -1, 1])]
def fits(cp):
    m = len(cp) - 1
    if m > len(seq) - 2: return False
    return all(sum(cp[i] * seq[n - m + i] for i in range(m + 1)) == 0 for n in range(m, len(seq)))
found = []
def rec(i, cur, deg, chosen):
    if deg > maxdeg: return
    if i == len(facs):
        if fits(cur): found.append((deg, list(chosen)))
        return
    rec(i + 1, cur, deg, chosen)
    name, p = facs[i]; maxm = 2 if len(p) == 2 else 1
    c = cur
    for mult in range(1, maxm + 1):
        c = [int(round(v)) for v in P.polymul(c, p)]
        chosen.append(name); rec(i + 1, c, deg + mult * (len(p) - 1), chosen)
    for _ in range(maxm):
        if chosen and chosen[-1] == name: chosen.pop()
rec(0, [-4, 1], 1, ['T-4'])
found.sort(); print(fn, key, 'terms', len(seq), 'fits', len(found))
for deg, ch in found[:12]: print('  degree', deg, 'checks', len(seq) - deg, ch)
