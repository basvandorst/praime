"""Independent validation: the harmonics I measure must REBUILD the narrow net.
psi(u) = -sum_{m>=1} sin(2 pi m u)/(pi m)  =>  sum_{x in N} psi(u_x) = -sum_m Im(S_m)/(pi m),
S_m = sum_{x in N} e(m u_x). Uses the recurrence e(mu) = e((m-1)u) e(u), renormalised, so it is an
independent route to the same numbers rather than a rerun of main.py's trig."""
import sys, os, json, math
import numpy as np
_D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _D)
sys.path.insert(0, os.path.join(_D, '..', 'h280'))
from passlib import block_passages
from xlevel import xlevel

Y = 10**10
d = block_passages(Y, 1.0)
target = float(d['B'][d['narrow']].sum())
e = xlevel(Y, 1.0)
uu = e['u'][e['narrow_x']]
direct = float(((uu - np.floor(uu)) - 0.5).sum())
print('passlib narrow net        = %.10f' % target)
print('direct sum of psi(u_x)    = %.10f' % direct)
print('agreement                 = %.3e' % abs(direct - target))

step = np.exp(2j * np.pi * (uu - np.floor(uu)))
cur = np.ones(uu.shape, dtype=np.complex128)
acc = 0.0
M = 60000
marks = (1, 2, 3, 10, 100, 1000, 5000, 15000, 30000, 60000)
out = []
for m in range(1, M + 1):
    cur *= step
    if m % 2000 == 0:
        cur /= np.abs(cur)
    acc += -float(cur.imag.sum()) / (math.pi * m)
    if m in marks:
        out.append((m, acc, (acc - target) / abs(target)))
        print('  partial to m=%6d : %13.5f   rel.err %9.4f' % (m, acc, (acc - target) / abs(target)),
              flush=True)
json.dump(dict(target=target, direct=direct, partials=out), open('valid.json', 'w'), indent=1)
