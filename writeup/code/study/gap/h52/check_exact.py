"""model total (all primitive directions t <= sqrt(2r)+2, actual phases) against the exact hull f0."""
import sys, math, numpy as np
from math import gcd
from deficit_model import model_E
from hull_dirs import analyse
R = int(sys.argv[1])
def alldirs(tmax):
    rows=[]; T2=int(tmax)+1
    for q in range(-T2,T2+1):
        for p in range(-T2,T2+1):
            n=q*q+p*p
            if n==0 or n>tmax*tmax or gcd(abs(q),abs(p))!=1: continue
            N=(q*pow(p%n,-1,n))%n if n>1 else 0
            rows.append((q,p,n,N))
    return np.array(rows,dtype=np.int64)
D=alldirs(math.sqrt(2*(R+6000))+3); q,p,n,N=D.T; t=np.sqrt(n.astype(float)); s=N/n
for r in [R, R+1, R+2, math.sqrt(16*R*R+12345)/4, math.sqrt(16*R*R+7777777)/4, math.sqrt(16*(R+3000)**2+99999)/4]:
    S = 16*r*r if float(r).is_integer() else int(round(16*r*r))
    r = math.sqrt(S)/4
    f0,_ = analyse(S)
    G=r*t; m0=np.floor(G).astype(np.int64); phi=G-m0; th=((m0%n)*N%n)/n; lam=t**3/r
    E=model_E(lam,s,phi,th)
    print("r=%.4f hull f0=%d model=%d  (t>106 part: %d)" % (r, f0, E.sum(), E[t>106].sum()))
