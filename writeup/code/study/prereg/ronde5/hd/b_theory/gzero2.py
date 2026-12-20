import sys
from fractions import Fraction
from lf import *
import lf
from gauss import gauss_angles
from collections import Counter
def ratq(x,tol=1e-10,qmax=1000):
    fr=Fraction(x).limit_denominator(qmax)
    return fr if abs(float(fr)-x)<tol else None
e=int(sys.argv[1]); m=int(sys.argv[2]); k=int(sys.argv[3]); verbose=len(sys.argv)>4
G=gauss_angles(k,m)
C=Counter(); nz=Counter()
for P in primes(e):
    th=zero_angles(P,logtable(P),m)
    hits=[]
    for i,t in enumerate(th):
        for j,(a,g) in G.items():
            r=ratq((t-g)%1)
            if r is not None: hits.append((i,j,r))
    nz[len({i for i,_,_ in hits})]+=1
    for i,j,r in hits: C[r]+=1
    if verbose: print(bin(P)[2:],["%.5f"%t for t in th],hits)
print("zeta distribution",dict(C)); print("number of gauss-type zeros per prime",dict(nz))
