import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from itertools import product
from fieldref import GF, theta_vals, canon, mulz, conj
out=[]
for p,e,n in [(2,1,2),(2,1,3),(2,1,4),(2,2,2),(2,2,3)]:
    F=GF(p,e); q=F.q; th=theta_vals(F,n); bs=list(th.keys())
    # does theta depend on b_n ?
    dep=False
    for b in bs:
        for v in range(q):
            bb=list(b); bb[n-1]=v
            if th[tuple(bb)]!=th[b]: dep=True; break
        if dep: break
    mods={}; offplane=0
    for y in product(range(q),repeat=n):
        vec=[0]*p
        for b in bs:
            s=th[b]
            for i in range(n): s=F.sub(s,F.mul(y[i],b[i]))
            vec[F.trace(s)]+=1
        W=canon(vec,p); mod2=mulz(W,conj(W,p),p)
        mods[mod2]=mods.get(mod2,0)+1
        if y[n-1]!=0 and any(W): offplane+=1
    out.append({"q":q,"n":n,"theta_depends_on_b_n":dep,
                "spectrum":{str(list(k)):v for k,v in sorted(mods.items())},
                "nonzero_W_off_y_n=0":offplane,
                "parseval":sum(k[0]*v for k,v in mods.items())==q**(2*n)})
    print(json.dumps(out[-1]))
json.dump(out,open("char2.json","w"),indent=1)
