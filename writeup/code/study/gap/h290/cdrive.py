import math
from fractions import Fraction as Fr
# Driver test: fix x0 and vary c = Y - x0^2.  If the inflation is "Y close to a square from
# above", rho should fall as c grows past o(x0).
x0=10**6; D=x0**3
for c in (0,1,2,10,100,1000,10**4,10**5,3*10**5,6*10**5,10**6,15*10**5,19*10**5):
    Y=x0*x0+c
    l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell)))
    nm=npl=0; sm=0; sp=0
    for t in range(ell):
        r=(Y*(x0*x0-x0*t+t*t))%D
        if M*r<D: nm+=1; sm+=r
        elif M*(D-r)<D: npl+=1; sp+=(D-r)
    nS=nm+npl; Ep=Fr(sm-sp,D)+Fr(npl-nm,2*M)
    print("c=%8d  c/x0=%.4f  ell=%5d M=%3d |S|=%5d rho=%.3f  |E'|=%.4f"
          %(c,c/x0,ell,M,nS,nS*M/(2.0*ell),float(abs(Ep))))
