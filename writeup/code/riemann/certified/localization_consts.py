import sys, math; sys.path.insert(0,'/home/bas/praime/writeup/code/riemann/certified')
import numpy as np
from scipy.integrate import quad
from kbm import K, K0, Z
m = 4
def S_inband(s, beta):
    f0 = K0(beta, m)
    return quad(lambda v: float(K(v,1.0,beta,m))*math.sin(s*v)/(math.pi*v) if v!=0 else float(K(0,1.0,beta,m))*s/math.pi, -1, 1, limit=400, points=[0])[0]/f0
def tails(s, beta, n):
    C0 = math.sqrt(2*math.pi)*beta**m; k0 = K0(beta,m); r = C0/k0
    lnw = lambda t: math.log(n*t/(2*math.pi))
    B = math.sqrt(n)*r/math.pi*quad(lambda t: lnw(t)*2*abs(float(Z(t,beta,m))), s, s+2000, limit=2000)[0]   # worst case, both signs of gamma
    E2 = r*r/math.pi*quad(lambda t: lnw(t)*(2*float(Z(t,beta,m)))**2, s, s+2000, limit=2000)[0] * 0.5    # rms: cos^2 average 1/2, n c/(q-1) -> 1
    return B, math.sqrt(E2)
print("s   beta=s/1.2   S(s)   | n=1e4: B/(ln n/4)  rms*sqrt(2lnN)/(ln n/4)   same/S")
for s in [2.4,3.6,4.8,6.0,7.2,8.4,9.6,10.8,12.0,13.2,14.4]:
    beta = s/1.2; n = 9999.0; N = 1e4
    S = S_inband(s,beta); B,E = tails(s,beta,n); thr = 0.25*math.log(n); w = E*math.sqrt(2*math.log(N))
    print(f"{s:5.1f} {beta:6.2f} {S:7.3f} | {B/thr:10.3g} {w/thr:10.3g} {w/thr/S:10.3g}")
print("\nproved threshold s* (B = ln n/4) versus n, beta = s/1.2:")
for n in [1e3,1e4,1e5,1e6,1e8]:
    lo,hi=4.0,40.0
    for _ in range(40):
        mid=(lo+hi)/2; B,_=tails(mid,mid/1.2,n)
        if B<0.25*math.log(n): hi=mid
        else: lo=mid
    print(f"  n={n:.0e}: s*={hi:.2f}   0.6 ln n = {0.6*math.log(n):.2f}   s* - 0.6 ln n = {hi-0.6*math.log(n):.2f}")
print("\nrandom-phase threshold (worst of N, no S correction / with S):")
for n in [1e4,1e5,1e6]:
    for corr in [False, True]:
        lo,hi=1.0,20.0
        for _ in range(40):
            mid=(lo+hi)/2; _,E=tails(mid,mid/1.2,n); w=E*math.sqrt(2*math.log(n)); 
            if corr: w/=S_inband(mid,mid/1.2)
            if w<0.25*math.log(n): hi=mid
            else: lo=mid
        print(f"  n={n:.0e} S-corrected={corr}: s={hi:.2f}")
