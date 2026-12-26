import numpy as np, math, json
from sympy import divisors
d=json.load(open('fam.json')); CP=0.6925430942
def hull_pts(Y,strict):
    z=int(Y**0.36); A=math.isqrt(Y)
    a=np.arange(z+1,A+1,dtype=np.int64); b=(Y//a)+1; hull=[]
    for p in zip(a.tolist(),b.tolist()):
        while len(hull)>=2:
            o,q=hull[-2],hull[-1]; cr=(q[0]-o[0])*(p[1]-o[1])-(q[1]-o[1])*(p[0]-o[0])
            if (cr<=0 if strict else cr<0): hull.pop()
            else: break
        hull.append(p)
    return np.array([h[0] for h in hull])
# (a) collinear check on the 3 Y
for (Y,xlo,xhi,V3,Vh) in d['hullcheck'][:6:2]:
    hs=hull_pts(Y,True); hc=hull_pts(Y,False)
    print("Y",Y,"block",xlo,xhi,"V3",V3,"vertices",int(((hs>xlo)&(hs<=xhi)).sum()),"with collinear",int(((hc>xlo)&(hc<=xhi)).sum()))
# (b) true vertex count, block A, 60 random + 60 smooth
rows=[]
for name in ('F1_random','F5_smooth'):
    for (Y,dA,dB) in d['res'][name][:60]:
        A=math.isqrt(Y); xlo,xhi=A//2,A; mu=CP*Y**(1/3)*math.log(2)
        hs=hull_pts(Y,True); Vt=int(((hs>xlo)&(hs<=xhi)).sum())
        nd=sum(1 for x in divisors(Y) if xlo<x<=xhi)
        rows.append((name,Y,dA*mu,Vt,nd,mu))
import collections
for name in ('F1_random','F5_smooth'):
    r=[x for x in rows if x[0]==name]
    v3=np.array([x[2] for x in r]); 
    # recover sum rho = V3 - (V3 - sum rho)... we need sum rho: recompute from model: V3model unknown here; use difference true - model via V3 stored? not stored; so report true V - (V3 - D*mu) = true - sum rho requires V3. 
    print(name,"n",len(r),"mean divisors %.1f"%np.mean([x[4] for x in r]))
json.dump(rows,open('hullcmp.json','w'))
