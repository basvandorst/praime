#!/usr/bin/env python3
"""Convert engine output b=[b_d,...,b_0] (P(x)=sum_j b_j*C(x,j), window x=0..N-1) to Q(x)/m
with integer coefficients, print values and verify primes.  usage: bin2poly.py N "bd,...,b0" """
import sys
from fractions import Fraction
from math import comb, lcm
def isprime(v):
    v=abs(v)
    if v<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if v%p==0: return v==p
    d=v-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        a%=v
        if a==0: continue
        x=pow(a,d,v)
        if x in (1,v-1): continue
        for _ in range(s-1):
            x=x*x%v
            if x==v-1: break
        else: return False
    return True
def falling(j):           # coefficients (low->high) of x(x-1)...(x-j+1)
    ff=[Fraction(1)]
    for i in range(j):
        new=[Fraction(0)]*(len(ff)+1)
        for k,c in enumerate(ff): new[k+1]+=c; new[k]-=c*i
        ff=new
    return ff
def convert(b_high_first):
    bj=list(reversed(b_high_first)); d=len(bj)-1
    co=[Fraction(0)]*(d+1)
    for j in range(d+1):
        for k,c in enumerate(falling(j)): co[k]+=c*bj[j]/Fraction(comb(j,j))/Fraction(1)  # placeholder
    # falling(j)/j! = C(x,j)
    co=[Fraction(0)]*(d+1)
    for j in range(d+1):
        fj=1
        for i in range(2,j+1): fj*=i
        for k,c in enumerate(falling(j)): co[k]+=c*bj[j]/fj
    m=1
    for c in co: m=lcm(m,c.denominator)
    Q=[int(c*m) for c in co]          # low->high
    return Q,m
if __name__=="__main__":
    N=int(sys.argv[1]); b=[int(t) for t in sys.argv[2].split(",")]
    Q,m=convert(b)
    terms=[]
    for k in range(len(Q)-1,-1,-1):
        if Q[k]: terms.append(f"{Q[k]:+d}*x^{k}" if k else f"{Q[k]:+d}")
    print(f"P(x) = ({' '.join(terms)}) / {m}")
    vals=[sum(Q[k]*x**k for k in range(len(Q)))//m for x in range(N)]
    pr=[isprime(v) for v in vals]
    run=0
    for p in pr:
        if p: run+=1
        else: break
    print(f"window x=0..{N-1}: primes={sum(pr)}, distinct primes={len(set(abs(v) for v,p in zip(vals,pr) if p))}, run from 0={run}")
    print("values:"," ".join(str(v) for v in vals))
