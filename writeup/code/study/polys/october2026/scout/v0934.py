from mpmath import mp, mpf, log10, floor
import gmpy2
mp.dps=40
def hits(p,kmax):
    L=len(str(p)); M=10**L
    o=1; x=p%M
    while x!=1: x=x*p%M; o+=1
    lp=log10(mpf(p)); lo=log10(mpf(p)); hi=log10(mpf(p+1))
    lo-=floor(lo); hi-=floor(hi)
    out=[]
    for k in range(1+o,kmax+1,o):
        f=k*lp; f-=floor(f)
        if lo<=f<hi: out.append(k)
    return o,out
for p,kmax in [(7499,400000),(211,200000),(13,20000),(17,20000)]:
    o,h=hits(p,kmax)
    print(p,"ord mod 10^L =",o,"k hits <=",kmax,":",h[:12])
    for k in h[:2]:
        s=str(gmpy2.mpz(p)**k); print("  exact check k=%d: starts %s ends %s"%(k,s[:len(str(p))],s[-len(str(p)):]))
