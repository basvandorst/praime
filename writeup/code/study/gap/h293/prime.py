from fractions import Fraction as Fr
import math, json
from sympy import nextprime
def stat(x0,c):
    Y=x0*x0+c; D=x0**3
    l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell)))
    T=math.isqrt(x0//M)+1
    um=[]; up=[]
    for t in range(min(T,ell),ell):
        r=(Y*(x0*x0-x0*t+t*t))%D
        if M*r<D: um.append(Fr(r*M,D))
        elif M*(D-r)<D: up.append(Fr((D-r)*M,D))
    out={}
    for name,u in (("minus",um),("plus",up)):
        n=len(u)
        if n<5: out[name]=None; continue
        cs=float(sum(u)-Fr(n,2)); scale=math.sqrt(n/12)
        out[name]=dict(n=n,centred=cs,scale=scale,Q=abs(cs)/scale)
    out["ell"]=ell; out["M"]=M; out["T"]=T
    return out
rows=[]
for size in (10**6,10**7,10**8):
    p=int(nextprime(size)); twop=2*int(nextprime(size//2))
    for label,x0 in (("10^k",size),("prime",p),("2*prime",twop)):
        r=stat(x0,1)
        m=r["minus"]; pl=r["plus"]
        rows.append(dict(size=size,label=label,x0=x0,**{k:r[k] for k in ("ell","M","T")},
                         Qm=m["Q"] if m else None, Qp=pl["Q"] if pl else None,
                         nm=m["n"] if m else 0, npl=pl["n"] if pl else 0))
        print("x0=%-10d %-8s ell=%6d M=%4d T=%5d   |S_-|=%4d Q_-=%.3f   |S_+|=%4d Q_+=%.3f"
              %(x0,label,r["ell"],r["M"],r["T"],
                m["n"] if m else 0, m["Q"] if m else -1,
                pl["n"] if pl else 0, pl["Q"] if pl else -1))
json.dump(rows,open("prime.json","w"),indent=1)
