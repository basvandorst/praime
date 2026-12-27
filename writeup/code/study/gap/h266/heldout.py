"""P7 held out: Y = 10^12 and a random Y near 10^10, same statistic as dual.py."""
import json, random
from math import isqrt, log, pi, sqrt, cos
def D(x):
    s = isqrt(x); return 2*sum(x//k for k in range(1, s+1)) - s*s
def dvals(K):
    d = [0]*(K+1)
    for i in range(1, K+1):
        for j in range(i, K+1, i): d[j] += 1
    return d
def main_term(x): return x*log(x) + (2*0.5772156649015329 - 1)*x + 0.25
def run(Y, label, Kmax):
    H = round(1.31*Y**(1/3.0))
    exact = D(Y+H) - D(Y); base = main_term(Y+H) - main_term(Y)
    d = dvals(Kmax); c = 1.0/(pi*2**0.5)
    acc = 0.0; hit1 = None; hitH = None; curve = []
    rt1 = (Y+H)**0.25; rt0 = Y**0.25
    for n in range(1, Kmax+1):
        if d[n]:
            w = d[n]*n**-0.75
            acc += w*(rt1*cos(4*pi*sqrt(n*(Y+H)) - pi/4) - rt0*cos(4*pi*sqrt(n*Y) - pi/4))
        r = abs(base + c*acc - exact)
        if n & (n-1) == 0: curve.append((n, round(r,3)))
        if hit1 is None and r < 1: hit1 = n
        if hitH is None and r < H/100.0: hitH = n
    print(f"{label}: Y={Y} H={H} exact={exact} K*(resid<1)={hit1} K*(resid<H/100)={hitH} "
          f"K*/H={None if hit1 is None else round(hit1/H,3)} K*/Y^(1/3)={None if hit1 is None else round(hit1/Y**(1/3.),3)}", flush=True)
    return dict(label=label, Y=Y, H=H, exact=exact, K_resid_lt_1=hit1, K_resid_lt_Hpct=hitH, curve=curve)
random.seed(4343)
Yr = random.randrange(10**10, 2*10**10)
res = [run(10**12, "heldout 1e12", 400000), run(Yr, "heldout random~1e10", 120000)]
json.dump(res, open("dual_heldout.json","w"), indent=1)
