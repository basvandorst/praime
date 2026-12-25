import numpy as np, math
SMALL=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
def primes_upto(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return np.flatnonzero(s)
PR=primes_upto(2000)
DMAX=800
D=np.arange(2,DMAX+1,2)
def cz(z):
    # prod_{l>z}(1-1/(l-1)^2), l up to 1e6 (tail < 1e-7)
    P=primes_upto(10**6); P=P[P>max(z,2)].astype(float)
    return float(np.exp(np.sum(np.log1p(-1/(P-1)**2))))
def mert(z):
    return float(np.prod([l/(l-1) for l in SMALL if l<=z]))
def pairfac(z):
    f=np.ones(len(D))
    for l in PR:
        if l>z and l>2 and l<=DMAX:
            f[D%l==0]*=(l-1)/(l-2)
    return f
_c={}
def law(p,z):
    """P[n,j]=P(gap=D[j] | p mod z#, ln p); p int64 array. Product law."""
    if z not in _c: _c[z]=(cz(z),mert(z),pairfac(z))
    c,m,pf=_c[z]
    adm=np.ones((len(p),len(D)),bool)
    for l in SMALL:
        if l<=z and l>2: adm&=((p[:,None]+D[None,:])%l)!=0
    q=(m*c/np.log(p.astype(float)))[:,None]*pf[None,:]
    q=np.minimum(q,0.999)*adm
    ls=np.cumsum(np.log1p(-q),axis=1)
    surv=np.exp(np.concatenate([np.zeros((len(p),1)),ls[:,:-1]],axis=1))
    return q*surv
def expo(p):
    L=np.log(p.astype(float))[:,None]
    return (1-np.exp(-2/L))*np.exp(-(D[None,:]-2)/L)
def cell_primes(a,b):
    hi=b+2000
    base=primes_upto(int(hi**.5)+1)
    s=np.ones(hi-a,bool)
    for l in base:
        st=max(l*l,(a+l-1)//l*l); s[st-a::l]=False
    P=np.flatnonzero(s)+a
    n=int(np.sum(P<b))
    return P[:n].astype(np.int64),(P[1:n+1]-P[:n]).astype(np.int64)
