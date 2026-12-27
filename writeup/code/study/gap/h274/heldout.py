import os, sys, json, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *
def isqrt_(n):
    x = int(n**0.5)
    while x*x > n: x -= 1
    while (x+1)*(x+1) <= n: x += 1
    return x
rnd = random.Random(20261227)
for _ in range(7): rnd.randrange(10**8, 10**9)   # burn the draws used in t3
Y = rnd.randrange(10**11, 2*10**11)
A = isqrt_(Y); x0 = A//4; rows = []
while x0 < A and len(rows) < 60:
    l, D = piece(Y, x0)
    if l >= 12:
        M = max(2, 4*isqrt_(l))
        r = resid(Y, x0, D, l)
        d, sm, sp, ni, W = delta_brute(r, D, M)
        # P2 on this piece
        f = sum(1 for t in range(l) if ((x0+t)*r[t] - Y*t**3) % D)
        rows.append(dict(x0=x0, l=l, M=M, delta=d, nint=ni, nS=sm+sp, p2fail=f,
                         cut=float(Y*l**3)/x0**4, band=4.0/l,
                         nsub_ratio=2*M*x0/(l*l), pred_ratio=8*(Y**0.5)/x0,
                         wasym=float(l)/D))
    x0 += max(1, l)
n = len(rows)
absd = sorted(abs(r['delta'])/r['nS']**0.5 for r in rows if r['nS'] > 0)
m = sum(r['delta'] for r in rows)/n
sd = (sum((r['delta']-m)**2 for r in rows)/(n-1))**0.5
res = dict(Y=Y, npieces=n, l_range=[min(r['l'] for r in rows), max(r['l'] for r in rows)],
  P1_bad=sum(1 for r in rows if abs(r['cut']-1) > r['band']),
  P1_worst=max(abs(r['cut']-1)/r['band'] for r in rows),
  P2_fail=sum(r['p2fail'] for r in rows), P2_n=sum(r['l'] for r in rows),
  P4_min_ratio=min(r['nsub_ratio'] for r in rows),
  P4_med_ratio=sorted(r['nsub_ratio'] for r in rows)[n//2],
  P4_law_maxrelerr=max(abs(r['nsub_ratio']/r['pred_ratio']-1) for r in rows),
  P4_below_10=sum(1 for r in rows if r['nsub_ratio'] < 10),
  P4_below_8=sum(1 for r in rows if r['nsub_ratio'] < 8),
  P6_max_window_expect=max(r['wasym'] for r in rows),
  P7_median=absd[len(absd)//2],
  nint_total=sum(r['nint'] for r in rows),
  mean_delta=m, se_delta=sd/n**0.5, z=m/(sd/n**0.5))
print(json.dumps(res, indent=1))
json.dump(res, open('heldout.json','w'), indent=1)
