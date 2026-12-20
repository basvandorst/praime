import sys, math
from fractions import Fraction
from lf import *
import lf

def isprime_int(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def primes_1modN(N,count,start=1<<30):
    out=[]; p=(start//N+1)*N+1
    while len(out)<count:
        if isprime_int(p): out.append(p)
        p+=N
    return out

def root_of_unity(N,p):
    fac=[q for q in range(2,N+1) if N%q==0 and all(q%r for r in range(2,q))]
    for g in range(2,p):
        w=pow(g,(p-1)//N,p)
        if all(pow(w,N//q,p)!=1 for q in fac): return w

def polygcd_deg(a,b,p):
    a=[x%p for x in a]; b=[x%p for x in b]
    def trim(v):
        while v and v[-1]==0: v.pop()
        return v
    a=trim(a); b=trim(b)
    while b:
        inv=pow(b[-1],p-2,p)
        while len(a)>=len(b):
            c=a[-1]*inv%p; sh=len(a)-len(b)
            for i,x in enumerate(b): a[sh+i]=(a[sh+i]-c*x)%p
            a=trim(a)
            if not a: break
        a,b=b,a
    return len(a)-1

def counts(P,log,m):
    e=deg(P); N=(1<<e)-1; s=N//m
    c=[[0]*m for _ in range(e)]
    for f in range(1,1<<e): c[deg(f)][((log[f]*s)%N)//s]+=1
    S=[]; acc=[0]*m
    for n in range(e-1):
        acc=[x+y for x,y in zip(acc,c[n])]; S.append(acc[:])
    return S

def certify(S,m,r,nprimes=12):
    q=r.denominator; N=m*q//math.gcd(m,q)
    worst=None
    for p in primes_1modN(N,nprimes):
        w=root_of_unity(N,p)
        for j in range(1,N):
            if math.gcd(j,N)!=1: continue
            wj=pow(w,j,p); zm=pow(wj,N//m,p); zq=pow(wj,(N//q)*r.numerator,p)
            R=[sum(cnt*pow(zm,i,p) for i,cnt in enumerate(v))%p for v in S]
            R2=[x*pow(zq,n,p)%p for n,x in enumerate(R)]
            d=polygcd_deg(R,R2,p)
            if d<1: return 0
            worst=d if worst is None else min(worst,d)
    return worst

if __name__=="__main__":
    def ratapprox2(x,tol=1e-10,qmax=1000):
        fr=Fraction(x).limit_denominator(qmax)
        return fr if abs(float(fr)-x)<tol else None
    lf.ratapprox=ratapprox2
    for e in map(int,sys.argv[1:]):
        N=(1<<e)-1; tot=ok=bad=0
        for P in primes(e):
            log=logtable(P)
            for m in divisors(N)[1:]:
                th=zero_angles(P,log,m); rp=lf.ratpairs(th)
                if not rp: continue
                S=counts(P,log,m)
                for r in sorted({x for _,_,x in rp}):
                    d=certify(S,m,r)
                    tot+=1
                    if d: ok+=1
                    else: bad+=1; print("NOT exact:",e,bin(P)[2:],m,r)
        print("degree",e,"candidate ratios",tot,"certified exact",ok,"rejected",bad); sys.stdout.flush()
