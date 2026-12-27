"""The forced interval need not start at t=0: t^2 + c = small (mod x0) has solutions
   near t0 = sqrt(k*x0 - c) for any integer k >= 0. So the exposed family is
   g = dist(c, x0*Z) < x0/M, and c = 0 (every even power of ten) is g = 0, its extreme."""
import sys, random, json
sys.path.insert(0, '.')
from grid import piece, sets_first_piece
from math import isqrt

def gval(Y):
    x0, c, l, M = piece(Y)
    k = round(c / x0) if x0 else 0
    return min(abs(c - j*x0) for j in range(0, 3)), x0 // M

def interior_baseline(Y, npieces=12, seed=1):
    """|S_-|/l averaged over interior pieces of the same Y (no forced interval by D3)."""
    x0, c, l, M = piece(Y)
    rnd = random.Random(seed)
    tot, cnt = 0, 0
    for _ in range(npieces):
        a = rnd.randrange(int(1.05*x0), 2*x0 - l - 1)
        s = 0
        for t in range(l):
            D = a + t
            if M * (Y % D) < D: s += 1
        tot += s; cnt += l
    return tot / cnt

random.seed(20261227)
rows = []
named = [('1e8', 10**8), ('1e10', 10**10), ('1e12', 10**12),
         ('1e12+1', 10**12+1), ('999999999989', 999999999989),
         ('1e12+500000 (c~x0/2)', 10**12 + 500000)]
cases = list(named)
for _ in range(8):
    x0 = random.randrange(10**5, 10**6)
    c  = random.randrange(int(0.3*x0), int(1.7*x0))
    cases.append(('rand c/x0=%.2f' % (c/x0), x0*x0 + c))

print('%-22s %8s %9s %9s %9s %9s %7s' % ('Y', 'c/x0', 'g', 'x0/M', 'first', 'interior', 'ratio'))
for lab, Y in cases:
    x0, c, l, M, Sm, Sp = sets_first_piece(Y)
    g, thr = gval(Y)
    first = len(Sm) / l
    base  = interior_baseline(Y)
    rows.append([lab, c/x0, g, thr, first, base, first/base if base else None])
    print('%-22s %8.4f %9d %9d %9.5f %9.5f %7.2f' % (lab, c/x0, g, thr, first, base, first/base))
json.dump(rows, open('gap.json', 'w'), indent=1)
exposed = [r for r in rows if r[2] < r[3]]
safe    = [r for r in rows if r[2] >= r[3]]
import statistics as st
print()
print('g < x0/M (exposed): n=%d  median ratio %.2f' % (len(exposed), st.median(r[6] for r in exposed)))
print('g >= x0/M (safe)  : n=%d  median ratio %.2f' % (len(safe), st.median(r[6] for r in safe)))
