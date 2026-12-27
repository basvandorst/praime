import os, sys, json, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *
def isqrt_(n):
    x = int(n**0.5)
    while x*x > n: x -= 1
    while (x+1)*(x+1) <= n: x += 1
    return x
out = {}
# ---- P3 extended past the registered 2000 cases ----
mism = 0; cases = 0; maxsteps = 0; viol = 0
for Y in (10**8, 10**9, 10**10, 10**12, 10**14):
    A = isqrt_(Y)
    for x0 in range(A//4, A, max(1, A//80)):
        l, D = piece(Y, x0)
        if l < 12: continue
        a, b, rl = linear_resid(Y, x0, D, l)
        for M in (max(2,4*isqrt_(l)), max(2,l//5), max(2,l//3), max(2,l//2), max(2,2*l), max(2,isqrt_(l)), 3, 7):
            cases += 1
            W = windows(D, M)
            sm = sum(1 for v in rl if v <= W); sp = sum(1 for v in rl if v >= D - W)
            STEPS[0] = 0
            d, sm2, sp2 = delta_linear(l, D, a, b, M)
            maxsteps = max(maxsteps, STEPS[0])
            if (sm2, sp2) != (sm, sp): mism += 1
            if STEPS[0] > 2.5*math.log2(D) + 10: viol += 1
out['P3'] = dict(cases=cases, mismatch=mism, maxsteps=maxsteps, bound_viol=viol)

# ---- the mechanism test: are (piece, M) pairs independent? ----
def pairs(Y, cap=140):
    A = isqrt_(Y); x0 = A//4; rows = []
    while x0 < A and len(rows) < cap:
        l, D = piece(Y, x0)
        if l >= 12:
            r = resid(Y, x0, D, l)
            Mb = max(2, 4*isqrt_(l))
            ds = []
            for mult in (1, 2, 4):
                d, sm, sp, ni, W = delta_brute(r, D, max(2, Mb//mult))
                ds.append(d)
            rows.append(ds)
        x0 += max(1, l)
    return rows
def corr(a, b):
    n = len(a); ma = sum(a)/n; mb = sum(b)/n
    sa = (sum((x-ma)**2 for x in a))**0.5; sb = (sum((x-mb)**2 for x in b))**0.5
    if sa == 0 or sb == 0: return None
    return sum((x-ma)*(y-mb) for x, y in zip(a, b))/(sa*sb)
res = {}
for Y, lab in ((10**8,'1e8'), (10**9,'1e9')):
    rows = pairs(Y)
    c = [[r[i] for r in rows] for i in range(3)]
    flat = [v for r in rows for v in r]
    npieces = len(rows); npairs = len(flat)
    m = sum(flat)/npairs
    sd = (sum((x-m)**2 for x in flat)/(npairs-1))**0.5
    se_naive = sd/npairs**0.5
    # correct SE: cluster by piece (mean per piece, then SE over pieces)
    pm = [sum(r)/3 for r in rows]
    mp = sum(pm)/npieces
    sdp = (sum((x-mp)**2 for x in pm)/(npieces-1))**0.5
    se_cluster = sdp/npieces**0.5
    res[lab] = dict(npieces=npieces, npairs=npairs, mean=m,
                    se_naive=se_naive, z_naive=m/se_naive,
                    se_cluster=se_cluster, z_cluster=mp/se_cluster,
                    inflation=se_cluster/se_naive,
                    corr_12=corr(c[0], c[1]), corr_14=corr(c[0], c[2]), corr_24=corr(c[1], c[2]))
out['cluster'] = res
print(json.dumps(out, indent=1))
json.dump(out, open('t4.json','w'), indent=1)
