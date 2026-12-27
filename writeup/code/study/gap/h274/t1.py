import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, random, sys
from core import *
out = {}
# --- P1: cut rule Y l^3 / x0^4 = 1 ---
rows = []
rnd = random.Random(20261227)
for Y in (10**8, 10**10):
    A = 1
    while (A+1)**2 <= Y: A += 1          # isqrt
    for x0 in range(A//8, A, max(1, A//40)):
        l, D = piece(Y, x0)
        if l < 12: continue
        rows.append((Y, x0, l, float(Y*l**3)/x0**4, 4.0/l))
bad = [r for r in rows if abs(r[3]-1) > r[4]]
out['P1'] = dict(n=len(rows), bad=len(bad), worst=max(abs(r[3]-1)/r[4] for r in rows))
# --- P2: (x0+t) r_t == Y t^3 mod x0^3, and Taylor identity ---
fail = 0; n = 0
for Y in (10**8, 10**10):
    A = 1
    while (A+1)**2 <= Y: A += 1
    for x0 in range(A//4, A, max(1, A//12)):
        l, D = piece(Y, x0)
        r = resid(Y, x0, D, l)
        for t in range(l):
            n += 1
            if ((x0+t)*r[t] - Y*t**3) % D != 0: fail += 1
out['P2'] = dict(n=n, fail=fail)
# --- P3: linear solver exact + step count ---
mism = 0; cases = 0; maxsteps = 0; bound_viol = 0
import math
for Y in (10**8, 10**10):
    A = 1
    while (A+1)**2 <= Y: A += 1
    for x0 in range(A//4, A, max(1, A//25)):
        l, D = piece(Y, x0)
        if l < 12: continue
        a, b, rl = linear_resid(Y, x0, D, l)
        for M in (max(2,int(4*l**0.5)), max(2,l//5), max(2,l//2)):
            cases += 1
            W = windows(D, M)
            sm = sum(1 for v in rl if v <= W); sp = sum(1 for v in rl if v >= D - W)
            STEPS[0] = 0
            d, sm2, sp2 = delta_linear(l, D, a, b, M)
            st = STEPS[0]; maxsteps = max(maxsteps, st)
            if (sm2, sp2) != (sm, sp): mism += 1
            if st > 2.5*math.log2(D) + 10: bound_viol += 1
out['P3'] = dict(cases=cases, mismatch=mism, maxsteps=maxsteps, bound_viol=bound_viol)
print(json.dumps(out, indent=1, default=str))
json.dump(out, open('t1.json','w'), indent=1, default=str)
