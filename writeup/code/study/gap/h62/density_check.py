# Is the 2.2x excess of near-resonant mixed pairs over the uniform-Poisson count a density effect?
import math, numpy as np
from math import gcd
Y0=1e9; H=20.0; R=math.sqrt(Y0); smax=Y0**0.18
n_lo=(0.3*R/2)**(2/3); n_hi=(6*R/2)**(2/3)
xi=[]
for q in range(1,int(math.sqrt(n_hi))+2):
    for p in range(q, int(q*smax)+1):
        n=q*p
        if n<n_lo or n>n_hi or gcd(q,p)!=1: continue
        e=pow(p,-1,q) if q>1 else 0
        xi.append(2*math.sqrt(n)*e/q)
xi=np.array(xi); D=len(xi)
# pairs within 1/H by sorting
xs=np.sort(xi); pairs=0; j=0
for i in range(D):
    while xs[i]-xs[j]>1/H: j+=1
    pairs+=i-j
# density-corrected Poisson: sum over bins of width 1/H of N_b^2 / ... ~ integral rho^2 / H
bins=np.arange(xs[0], xs[-1]+2/H, 1/H)
Nb,_=np.histogram(xs,bins)
dens_pairs = (Nb.astype(float)**2).sum()/2  # pairs within ~1/H predicted from local density
unif = D*(D-1)/(xs[-1]-xs[0])/H
print(f"D={D} pairs={pairs} uniform-Poisson={unif:.0f} density-Poisson={dens_pairs:.0f} max bin={Nb.max()} mean bin={Nb.mean():.2f}")
# distinct exact coincidences
u,c=np.unique(np.round(xs,9),return_counts=True); print("exact coincidences (multiplicity>1):", int((c>1).sum()), "max mult", int(c.max()))
