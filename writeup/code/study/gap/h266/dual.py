"""P3/P4: how long must the Voronoi dual sum be to reproduce the exact band count?"""
import sys, json
from math import isqrt, log, pi, sqrt, cos, floor
def D(x):                      # exact, hyperbola method
    s = isqrt(x); return 2*sum(x//k for k in range(1, s+1)) - s*s
def dvals(K):                  # d(n) for n<=K
    d = [0]*(K+1)
    for i in range(1, K+1):
        for j in range(i, K+1, i): d[j] += 1
    return d
def main_term(x): return x*log(x) + (2*0.5772156649015329 - 1)*x + 0.25
def run(Y, label, Kmax=200000):
    H = round(1.31*Y**(1/3.0))
    exact = D(Y+H) - D(Y)
    base = main_term(Y+H) - main_term(Y)
    d = dvals(Kmax)
    c = 1.0/(pi*2**0.5)
    acc = 0.0; curve = []; hit1 = None; hitH = None
    rt1 = (Y+H)**0.25; rt0 = Y**0.25
    for n in range(1, Kmax+1):
        if d[n]:
            w = d[n]*n**-0.75
            acc += w*(rt1*cos(4*pi*sqrt(n*(Y+H)) - pi/4) - rt0*cos(4*pi*sqrt(n*Y) - pi/4))
        pred = base + c*acc
        r = abs(pred-exact)
        if n & (n-1) == 0 or n in (3,5,10,30,100,300,1000,3000,10000,30000,100000):
            curve.append((n, round(r,3)))
        if hit1 is None and r < 1: hit1 = n
        if hitH is None and r < H/100.0: hitH = n
    print(f"{label}: Y={Y} H={H} exact={exact} | first K with resid<1: {hit1} | resid<H/100={H/100.0:.1f}: {hitH}")
    print("   curve (K, |resid|):", curve[:18])
    return dict(label=label, Y=Y, H=H, exact=exact, K_resid_lt_1=hit1, K_resid_lt_Hpct=hitH,
                Y13=Y**(1/3.0), curve=curve)
res = [run(10**8,"1e8"), run(10**9,"1e9"), run(10**10,"1e10")]
json.dump(res, open("dual_main.json","w"), indent=1)
for r in res:
    if r["K_resid_lt_Hpct"]: print(f'  {r["label"]}: K/Y^(1/3) = {r["K_resid_lt_Hpct"]/r["Y13"]:.4f}')
