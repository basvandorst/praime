# Adversarial scan.  CHANGE OF METHOD, recorded: the registration said ">= 500 pieces" without
# saying how to choose x0.  Tiling upward blows up (x0 -> infinity at finite piece index, since
# dx/dn = x^(4/3)/Y^(1/3)), so pieces are SAMPLED uniformly in the band [sqrt(Y), 2 sqrt(Y)]
# with a fixed seed.  Sampling is also the fairer test: tiled pieces concentrate at the band top.
from fractions import Fraction as Fr
import math, json, random
def piece(Y,x0):
    l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell)))
    D=x0**3; nm=npl=0; sm=0; sp=0
    for t in range(ell):
        r=(Y*(x0*x0-x0*t+t*t))%D
        if M*r<D: nm+=1; sm+=r
        elif M*(D-r)<D: npl+=1; sp+=(D-r)
    nS=nm+npl
    Ep=Fr(sm-sp,D)+Fr(npl-nm,2*M)
    return dict(x0=x0,ell=ell,M=M,nS=nS,aEp=float(abs(Ep)),rho=(nS*M)/(2.0*ell))
random.seed(333777)
per={}; allr=[]
for Y,n in ((10**8,140),(10**10,140),(10**12,80),(44905613779,140),(7349820031403,50)):
    A=math.isqrt(Y); rows=[piece(Y,random.randrange(A,2*A)) for _ in range(n)]
    per[str(Y)]=dict(n=n,maxrho=max(r["rho"] for r in rows),maxEp=max(r["aEp"] for r in rows),
                     over=sum(1 for r in rows if r["aEp"]>=0.5))
    allr+=rows
    print("Y=%-15d n=%3d  max rho=%.3f  max|E'|=%.4f  |E'|>=1/2: %d"%(Y,n,per[str(Y)]["maxrho"],per[str(Y)]["maxEp"],per[str(Y)]["over"]))
# divisor-aligned x0 at 1e10 and 1e12
for Y in (10**10,10**12):
    A=math.isqrt(Y); divs=[d for d in range(A,2*A) if Y%d==0][:40]
    if divs:
        rows=[piece(Y,d) for d in divs]
        print("aligned Y=%-13d n=%2d  max rho=%.3f  max|E'|=%.4f  |E'|>=1/2: %d"
              %(Y,len(rows),max(r["rho"] for r in rows),max(r["aEp"] for r in rows),sum(1 for r in rows if r["aEp"]>=0.5)))
        per["aligned_%d"%Y]=dict(n=len(rows),maxrho=max(r["rho"] for r in rows),maxEp=max(r["aEp"] for r in rows),
                                 over=sum(1 for r in rows if r["aEp"]>=0.5))
ov=sum(1 for r in allr if r["aEp"]>=0.5)
print("TOTAL sampled: %d pieces  max rho=%.3f  max|E'|=%.4f  over=%d (%.2f %%)"
      %(len(allr),max(r["rho"] for r in allr),max(r["aEp"] for r in allr),ov,100*ov/len(allr)))
json.dump(per,open("adv2.json","w"),indent=1)
