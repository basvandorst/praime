"""Unregistered adversarial checks: divisor-aligned x0, and degrees d = 2,3,4,5."""
import json, math
from sympy import symbols, series, Rational, floor as sfloor

def taylor_num(Y, x0, t, d):
    """exact numerator of the degree-d Taylor polynomial of Y/(x0+t) over x0^(d+1):
       P_d(t) = Y * sum_{i<=d} (-t)^i x0^(d-i) / x0^(d+1)"""
    return Y * sum((-t)**i * x0**(d-i) for i in range(d+1))

def census(Y, x0, d, l):
    D = x0**(d+1); pos = neg = 0; mx = -9; mn = 9
    for t in range(l):
        fP = taylor_num(Y, x0, t, d) // D
        fQ = Y // (x0 + t)
        j = fP - fQ
        mx = max(mx, j); mn = min(mn, j)
        if j > 0: pos += 1
        elif j < 0: neg += 1
    return dict(l=l, pos=pos, neg=neg, minjump=mn, maxjump=mx)

def cutlen(Y, x0, d):
    """largest l with |eps(l-1)| <= 1 ; eps = Y t^(d+1)/(x0^(d+1)(x0+t))"""
    lo, hi = 1, 2
    f = lambda t: Y * t**(d+1) <= x0**(d+1) * (x0 + t)
    while f(hi-1): hi *= 2
    while hi - lo > 1:
        m = (lo+hi)//2
        if f(m-1): lo = m
        else: hi = m
    return lo

out = {}
# (a) divisor-aligned x0 -- the adversarial piece of sections 286/312/317/321
Y = 10**10
for x0 in (100000, 125000, 99991):        # 100000 | 1e10, 125000 | 1e10, 99991 prime (does not divide)
    l = cutlen(Y, x0, 2)
    c = census(Y, x0, 2, l); c["x0_divides_Y"] = (Y % x0 == 0)
    out["div_%d" % x0] = c
    print("x0=%6d  x0|Y=%-5s l=%4d  pos=%4d neg=%4d  jumps[%d,%d]"
          % (x0, Y % x0 == 0, c["l"], c["pos"], c["neg"], c["minjump"], c["maxjump"]))
# (b) degrees 2..5 at a random-ish x0
print()
for d in (2,3,4,5):
    x0 = 101113
    l = cutlen(Y, x0, d)
    c = census(Y, x0, d, min(l, 4000))
    out["deg_%d" % d] = c
    print("d=%d  l=%6d (censused %5d)  pos=%5d neg=%5d  jumps[%d,%d]"
          % (d, l, min(l,4000), c["pos"], c["neg"], c["minjump"], c["maxjump"]))
json.dump(out, open("adv.json","w"), indent=1)
