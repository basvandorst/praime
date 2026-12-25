import numpy as np, random, math
from fractions import Fraction
from facets4 import unimodular_for, lll
from math import gcd
random.seed(7); viol=0; tested=0; attained=0; minratio=10.0
cnt=0
while cnt<200:
    v=[random.randint(-14,14) for _ in range(4)]
    n=sum(x*x for x in v)
    if n==0 or n>200: continue
    if gcd(gcd(abs(v[0]),abs(v[1])),gcd(abs(v[2]),abs(v[3])))!=1: continue
    cnt+=1
    U=unimodular_for(v); w=np.array([int(x) for x in U[:,0]]); K=np.array(lll([[int(x) for x in U[:,i]] for i in range(1,4)]),dtype=np.int64)
    # dist(k sigma, L)^2 = min over y in Z^4 with <y,v>=k of |y|^2 - k^2/n ; y = k w + c K
    G=(K@K.T).astype(float); Ginv=np.linalg.inv(G)
    for k in range(1,n):
        if (k*k)%n==0: continue
        tested+=1
        y0=k*w; # minimise |y0 + cK|^2 over integer c: CVP in 3-d, brute force around real minimiser
        c0=-Ginv@(K@y0.astype(float))
        best=None
        for dc in np.array(np.meshgrid(*[range(-2,3)]*3,indexing='ij')).reshape(3,-1).T:
            c=np.round(c0).astype(int)+dc; y=y0+c@K; val=int(y@y)
            if best is None or val<best: best=val
        d2=Fraction(best)-Fraction(k*k,n); bound=1-Fraction(k*k%n,n)
        if d2<bound: viol+=1
        if d2==bound: attained+=1
        minratio=min(minratio,float(d2/bound))
print("DIOPH4 directions=200 pairs_tested=%d violations=%d bound_attained=%d min_ratio=%.6f"%(tested,viol,attained,minratio))
