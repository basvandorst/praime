# The adversary section 333 named, sampled properly: divisor-aligned x0 on highly composite Y.
from fractions import Fraction as Fr
import math, json
def piece(Y,x0):
    l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell)))
    D=x0**3; nm=npl=0; sm=0; sp=0
    for t in range(ell):
        r=(Y*(x0*x0-x0*t+t*t))%D
        if M*r<D: nm+=1; sm+=r
        elif M*(D-r)<D: npl+=1; sp+=(D-r)
    nS=nm+npl
    return dict(x0=x0,ell=ell,M=M,nS=nS,aEp=float(abs(Fr(sm-sp,D)+Fr(npl-nm,2*M))),rho=(nS*M)/(2.0*ell))
def divisors_in(Y,lo,hi,cap):
    out=[]
    d=1
    while d*d<=Y and len(out)<cap*4:
        if Y%d==0:
            for q in (d, Y//d):
                if lo<=q<hi: out.append(q)
        d+=1
    return sorted(set(out))[:cap]
res={}
for Y,name in ((963761198400,"HCN 963761198400 (6720 divisors)"),(735134400,"HCN 735134400"),(10**12,"10^12")):
    A=math.isqrt(Y); dv=divisors_in(Y,A,2*A,60)
    if not dv: print(name,"no divisors in band"); continue
    rows=[piece(Y,x) for x in dv]
    mr=max(r["rho"] for r in rows); me=max(r["aEp"] for r in rows)
    ov=sum(1 for r in rows if r["aEp"]>=0.5)
    print("%-36s n=%2d  max rho=%.3f  max|E'|=%.4f  |E'|>=1/2: %d  (worst x0=%d)"
          %(name,len(rows),mr,me,ov,max(rows,key=lambda r:r["aEp"])["x0"]))
    res[name]=dict(n=len(rows),maxrho=mr,maxEp=me,over=ov)
json.dump(res,open("align.json","w"),indent=1)
