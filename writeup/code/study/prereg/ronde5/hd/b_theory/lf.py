import cmath, math, sys
from fractions import Fraction

def deg(a): return a.bit_length()-1
def pmod(a,p):
    dp=deg(p)
    while a and deg(a)>=dp: a^=p<<(deg(a)-dp)
    return a
def mulmod(a,b,p):
    r=0; dp=deg(p)
    while b:
        if b&1: r^=a
        b>>=1; a<<=1
        if a>>dp&1: a^=p
    return r
def primes(e):
    out=[]
    small=[]
    for d in range(1,e//2+1):
        for f in range(1<<d,2<<d):
            if all(pmod(f,g) for g in small if deg(g)<=d//2): small.append(f)
    for f in range(1<<e,2<<e):
        if all(pmod(f,g) for g in small if 2*deg(g)<=e): out.append(f)
    return out
def logtable(P):
    e=deg(P); N=(1<<e)-1
    for g in range(2,1<<e):
        log={}; x=1
        for l in range(N):
            if x in log: break
            log[x]=l; x=mulmod(x,g,P)
        if len(log)==N: return log
def divisors(n): return [d for d in range(1,n+1) if n%d==0]
def lcoeffs(P,log,m):
    e=deg(P); N=(1<<e)-1; s=N//m
    c=[0j]*e
    for f in range(1,1<<e):
        c[deg(f)]+=cmath.exp(2j*math.pi*((log[f]*s)%N)/N)
    return c
def roots(c):
    c=c[:]
    while abs(c[-1])<1e-9: c.pop()
    n=len(c)-1
    z=[0.7*cmath.exp(1j*(0.4+2*math.pi*k/n)) for k in range(n)]
    for it in range(2000):
        mv=0
        for k in range(n):
            pv=0
            for a in reversed(c): pv=pv*z[k]+a
            den=c[-1]
            for j in range(n):
                if j!=k: den*=(z[k]-z[j])
            dz=pv/den; z[k]-=dz; mv=max(mv,abs(dz))
        if mv<1e-15: break
    return z
def ratapprox(x,tol=1e-9,qmax=1000):
    fr=Fraction(x).limit_denominator(qmax)
    return fr if abs(float(fr)-x)<tol else None
def zero_angles(P,log,m):
    c=lcoeffs(P,log,m)
    z=roots(c)
    th=[]
    for w in z:
        if abs(abs(w)-1)<1e-6: continue
        rho=1/w
        th.append((cmath.phase(rho)/(2*math.pi))%1)
    return sorted(th)
def ratpairs(th):
    out=[]
    for i in range(len(th)):
        for j in range(i+1,len(th)):
            r=ratapprox((th[j]-th[i])%1)
            if r is not None and r!=0: out.append((i,j,r))
    return out
def minlift(e,m):
    for k in range(1,e):
        if e%k==0 and ((1<<k)-1)%m==0: return k
    return None
