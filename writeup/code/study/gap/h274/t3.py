import os, sys, json, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *
def isqrt_(n):
    x = int(n**0.5)
    while x*x > n: x -= 1
    while (x+1)*(x+1) <= n: x += 1
    return x
out = {}

# ---- P2 extended to >= 20000 pairs, P3 extended to >= 2000 cases ----
f2 = 0; n2 = 0
for Y in (10**8, 10**9, 10**10):
    A = isqrt_(Y)
    for x0 in range(A//4, A, max(1, A//30)):
        l, D = piece(Y, x0); r = resid(Y, x0, D, l)
        for t in range(l):
            n2 += 1
            if ((x0+t)*r[t] - Y*t**3) % D: f2 += 1
out['P2'] = dict(n=n2, fail=f2)

mism = 0; cases = 0; maxsteps = 0; viol = 0
for Y in (10**8, 10**9, 10**10, 10**12):
    A = isqrt_(Y)
    for x0 in range(A//4, A, max(1, A//60)):
        l, D = piece(Y, x0)
        if l < 12: continue
        a, b, rl = linear_resid(Y, x0, D, l)
        for M in (max(2,4*isqrt_(l)), max(2,l//5), max(2,l//2), max(2,2*l), max(2,isqrt_(l))):
            cases += 1
            W = windows(D, M)
            sm = sum(1 for v in rl if v <= W); sp = sum(1 for v in rl if v >= D - W)
            STEPS[0] = 0
            d, sm2, sp2 = delta_linear(l, D, a, b, M)
            maxsteps = max(maxsteps, STEPS[0])
            if (sm2, sp2) != (sm, sp): mism += 1
            if STEPS[0] > 2.5*math.log2(D) + 10: viol += 1
out['P3'] = dict(cases=cases, mismatch=mism, maxsteps=maxsteps, bound_viol=viol)

# ---- P5: longest prefix on which Y s^2 mod D is an arithmetic progression ----
worst = 0; rows5 = []
for Y in (10**8, 10**10):
    A = isqrt_(Y)
    for x0 in range(A//4, A, max(1, A//15)):
        l, D = piece(Y, x0)
        if l < 12: continue
        q = [(Y*s*s) % D for s in range(min(l, 50))]
        L = 2
        while L < len(q) and (q[L] - q[L-1]) % D == (q[1] - q[0]) % D: L += 1
        rows5.append(L); worst = max(worst, L)
out['P5'] = dict(n=len(rows5), max_AP_prefix=worst, all_equal_2=all(x == 2 for x in rows5))

# ---- sign mechanism: per-Y mean of Delta across pieces, vs nominal within-Y SE ----
def perY(Y, cap=60):
    A = isqrt_(Y); x0 = A//4; ds = []; nint = 0
    while x0 < A and len(ds) < cap:
        l, D = piece(Y, x0)
        if l >= 12:
            M = max(2, 4*isqrt_(l))
            r = resid(Y, x0, D, l)
            d, sm, sp, ni, W = delta_brute(r, D, M)
            ds.append(d); nint += ni
        x0 += max(1, l)
    if len(ds) < 10: return None
    m = sum(ds)/len(ds)
    sd = (sum((x-m)**2 for x in ds)/(len(ds)-1))**0.5
    return dict(Y=Y, n=len(ds), mean=m, se=sd/len(ds)**0.5, nint=nint)
rnd = random.Random(20261227)
per = []
for _ in range(30):
    Y = rnd.randrange(10**8, 10**9)
    r = perY(Y)
    if r: per.append(r)
means = [p['mean'] for p in per]
mm = sum(means)/len(means)
sdm = (sum((x-mm)**2 for x in means)/(len(means)-1))**0.5
nomse = sum(p['se'] for p in per)/len(per)
out['sign'] = dict(nY=len(per), mean_of_means=mm, sd_of_means=sdm,
                   mean_nominal_SE=nomse, ratio_sd_to_nominalSE=sdm/nomse,
                   z_of_mean_of_means=mm/(sdm/len(means)**0.5),
                   frac_Y_with_nint=sum(1 for p in per if p['nint'] > 0)/len(per),
                   n_beyond_2nominal=sum(1 for p in per if abs(p['mean']) > 2*p['se']))
print(json.dumps(out, indent=1))
json.dump(out, open('t3.json','w'), indent=1)
