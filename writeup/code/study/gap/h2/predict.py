# Prediction WITHOUT prime data of the ranges: rough counts from small primes only, prime counts from PNT density.
import numpy as np, math, json, sys
def primes_upto(n):
    s = np.ones(n+1, bool); s[:2] = False
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]
def rough_count(lo, L, z, P):
    seg = np.ones(L, bool)
    for l in P[P <= z]:
        st = (lo + l - 1)//l*l; seg[st-lo::l] = False
    return int(seg.sum())
P = primes_upto(20000)
out = {}
for lo in (3_000_000_000, 5_000_000_000_000):
    L = 400_000; x = lo + L/2; lnx = math.log(x)
    npred = L/lnx   # PNT local density
    row = {}
    for z in (31, 211, 1009, 10007):
        R = rough_count(lo, L, z, P)
        mert = math.prod(1-1/l for l in P[P <= z])
        u = lnx/math.log(z)
        buch = (1+math.log(u-1))/u if u <= 3 else None   # u*omega(u) for 2<=u<=3
        row[z] = dict(rough=R, pred_mean_queries=R/npred, band=(0.97*R/npred, 1.03*R/npred),
                      mertens_form=lnx*mert, buchstab_form=(buch if buch else float('nan')), u=u)
    out[lo] = row
json.dump(out, open('pred.json','w'), indent=1)
for lo,row in out.items():
    for z,r in row.items():
        print(lo, z, "rough=%d pred=%.3f band=[%.3f,%.3f] mertens=%.3f buchstab(u omega)=%.3f u=%.2f"%(r['rough'],r['pred_mean_queries'],*r['band'],r['mertens_form'],r['buchstab_form'],r['u']))
