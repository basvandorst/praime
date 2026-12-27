from fractions import Fraction as Fr
import math
for Y in (10**14,10**16,10**18):
    x0=math.isqrt(Y); l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell)))
    D=x0**3; T=math.isqrt(x0//M)+1
    um=[]; up=[]
    for t in range(T,ell):
        r=(Y*(x0*x0-x0*t+t*t))%D
        if M*r<D: um.append(Fr(r*M,D))             # u in [0,1)
        elif M*(D-r)<D: up.append(Fr((D-r)*M,D))
    mm=sum(um)/len(um) if um else 0; mp=sum(up)/len(up) if up else 0
    print("Y=%-20d |S_-rest|=%4d mean u=%.4f   |S_+|=%4d mean u'=%.4f   sum(u-1/2)=%8.2f  sum(u'-1/2)=%8.2f"
          %(Y,len(um),float(mm),len(up),float(mp),
            float(sum(um)-Fr(len(um),2)),float(sum(up)-Fr(len(up),2))))
