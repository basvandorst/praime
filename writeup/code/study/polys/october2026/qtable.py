#!/usr/bin/env python3
"""Exact conditional prime probability q(v) = P(|v| prime | v coprime to all p<=P1), by sieving sample intervals."""
import math, sys
P1=int(sys.argv[1]) if len(sys.argv)>1 else 61
def small_primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
sp=small_primes(P1)
def q_at(v0,width=200000):
    lo=max(v0-width//2,2); hi=lo+width
    seg=bytearray([1])*width            # is prime
    rough=bytearray([1])*width          # coprime to all p<=P1
    for p in small_primes(int(math.isqrt(hi))+1):
        start=max(p*p,((lo+p-1)//p)*p)
        for m in range(start,hi,p): seg[m-lo]=0
        if p<=P1:
            for m in range(((lo+p-1)//p)*p,hi,p): rough[m-lo]=0
    nr=sum(rough); npr=sum(1 for i in range(width) if rough[i] and seg[i])
    return npr/nr if nr else 0.0
pts=[3e2,1e3,3e3,1e4,3e4,1e5,3e5,1e6,3e6,1e7,3e7,1e8,3e8,1e9]
print(f"P1={P1}: v, exact q(v), Mertens e^g ln(P1)/ln v")
for v in pts:
    v=int(v); q=q_at(v, width=min(200000,max(1000,v)))
    print(f"{v:>12d} {q:7.4f} {min(1.0,math.exp(0.5772)*math.log(P1)/math.log(v)):7.4f}",flush=True)
