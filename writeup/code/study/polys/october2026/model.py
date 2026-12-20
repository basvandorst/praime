#!/usr/bin/env python3
"""Heuristic model (Dress-Landreau style) for 'n of n' prime-generating polynomials.

Lattice: integer-valued polynomials of degree <= d in the binomial basis C(x,j),
evaluated on the window x = 0..n-1.  Body: RMS value bound  sum P(x)^2 <= n*B^2.
Expected hits = (#lattice points in body) * (admissible fraction prod_p D_d(p))
                * E[ prod_x q(|P(x)|) ]  with q(v) = min(1, e^gamma ln n / ln v).
Pure python (no numpy on this box).
"""
import math, random, sys
from math import comb, log, exp, pi, gamma as Gamma

EULER_GAMMA = 0.5772156649015329

def primes_upto(n):
    s = bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]

def D(d,p):
    """DL Prop.1: probability a random degree-d poly mod p has no root in F_p."""
    m=min(d,p-1)
    return (1-1/p)*sum((-1)**k*comb(p-1,k)*p**(-k) for k in range(m+1))

def admissible_fraction(d,n):
    f=1.0
    for p in primes_upto(n): f*=D(d,p)
    return f

def cholesky(G):
    k=len(G); L=[[0.0]*k for _ in range(k)]
    for i in range(k):
        for j in range(i+1):
            s=G[i][j]-sum(L[i][m]*L[j][m] for m in range(j))
            L[i][j]=math.sqrt(s) if i==j else s/L[j][j]
    return L

def model(d,n,B,samples=20000,seed=1):
    A=[[comb(x,j) for j in range(d+1)] for x in range(n)]
    k=d+1
    G=[[sum(A[x][i]*A[x][j] for x in range(n)) for j in range(k)] for i in range(k)]
    L=cholesky(G)
    detG=1.0
    for i in range(k): detG*=L[i][i]**2
    R=B*math.sqrt(n)                       # ellipsoid  b^T G b <= R^2
    vol_ball=pi**(k/2)/Gamma(k/2+1)*R**k
    N=vol_ball/math.sqrt(detG)             # lattice points in body
    # Monte Carlo of size factor: uniform in ellipsoid. y = L^T b uniform in ball(R).
    rnd=random.Random(seed)
    # solve L^T b = y  (back substitution)
    logs=[]
    c=EULER_GAMMA; lnn=log(n)
    for _ in range(samples):
        g=[rnd.gauss(0,1) for _ in range(k)]
        nr=math.sqrt(sum(t*t for t in g))
        r=R*rnd.random()**(1/k)
        y=[t/nr*r for t in g]
        b=[0.0]*k
        for i in range(k-1,-1,-1):
            s=y[i]-sum(L[m][i]*b[m] for m in range(i+1,k))
            b[i]=s/L[i][i]
        lp=0.0
        for x in range(n):
            v=abs(sum(b[j]*A[x][j] for j in range(k)))
            if v<2: v=2
            q=min(1.0, exp(c)*lnn/log(v))
            lp+=log(q)
        logs.append(lp)
    mx=max(logs)
    size=exp(mx)*sum(exp(t-mx) for t in logs)/len(logs)
    C=admissible_fraction(d,n)
    return dict(d=d,n=n,B=B,N=N,C=C,size=size,p_hit=C*size,E=N*C*size)

if __name__=="__main__":
    n=int(sys.argv[1]) if len(sys.argv)>1 else 59
    print(f"n={n}   (q(v)=min(1,e^g ln n/ln v); body: RMS|P|<=B over window)")
    print(f"{'d':>2} {'B':>8} {'N(cands)':>10} {'admiss':>9} {'size':>9} {'p_hit':>9} {'E[hits]':>9}")
    for d in [4,5,6,7,8,9]:
        for B in [1e5,1e6,1e7,1e8,1e9,1e10]:
            m=model(d,n,B,samples=4000)
            print(f"{d:2d} {B:8.0e} {m['N']:10.2e} {m['C']:9.2e} {m['size']:9.2e} {m['p_hit']:9.2e} {m['E']:9.2e}")
        sys.stdout.flush()
