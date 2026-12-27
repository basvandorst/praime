import sys, random, json, math, statistics as st
from fractions import Fraction
sys.path.insert(0, '.')
from grid import piece, sets_first_piece, forced_T
from run_gap import interior_baseline
from run_v import Vratio
from run_q2 import Q

random.seed(777013)
x0r = random.randrange(3*10**6, 4*10**6)
cr  = random.randrange(int(0.3*x0r), int(1.7*x0r))
cases = [('1e13 (odd power)', 10**13), ('rand near 1e13', x0r*x0r + cr)]
out = []
print('%-20s %9s %10s %9s %7s %9s %8s' % ('Y', 'c/x0', 'g/thr', 'first/int', 'V/n^2', 'Q-', 'n'))
for lab, Y in cases:
    x0, c, l, M, Sm, Sp = sets_first_piece(Y)
    g = min(abs(c - j*x0) for j in range(0, 3)); thr = x0 // M
    first = len(Sm)/l
    base  = interior_baseline(Y)
    v, n, inv = Vratio(Y)
    q, nq = Q(Y, '-')
    out.append([lab, c/x0, g/thr, first/base, v, q, nq])
    print('%-20s %9.4f %10.3f %9.3f %7.5f %9.4f %8d' % tuple(out[-1]))
json.dump(out, open('heldout.json', 'w'), indent=1)
print()
print('H1 (10^13 ratio near 1, not 3):', 'HOLDS' if out[0][3] < 1.6 else 'FAILS', '-> %.3f' % out[0][3])
print('H2 (V/n^2 in [0.98,1.00]):', 'HOLDS' if all(0.98 <= r[4] <= 1.0 for r in out) else 'FAILS')
print('H3 (Q- < 0.45 at both):', 'HOLDS' if all(r[5] < 0.45 for r in out) else 'FAILS')
