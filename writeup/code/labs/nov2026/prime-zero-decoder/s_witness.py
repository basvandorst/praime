import math, collections
from sympy import jacobi_symbol, isprime, nextprime, primerange
def kron(Dmodn_func, n):
    """Kronecker symbol (D/n) for D = 1 mod 8: the factor 2 contributes +1, so use the odd part of n"""
    m=n
    while m%2==0: m//=2
    if m==1: return 1
    return jacobi_symbol(Dmodn_func(m)%m, m)
def least_minus(B,k,kind,cap=400):
    # D = 1 + 8k*B!  (kind 'fact')  or  1 + 8k*B#  (kind 'prim')
    for n in range(B+1,B+cap):
        m=n
        while m%2==0: m//=2
        if m==1: continue
        f=1
        if kind=='fact':
            for i in range(2,B+1): f=f*i%m
        else:
            for q in primerange(2,B+1): f=f*q%m
        if jacobi_symbol((1+8*k*f)%m,m)==-1: return n
    return None
for kind in ('fact','prim'):
    for k in (1,2,3):
        bad=0; none=0; tot=0; idx=collections.Counter()
        for B in list(range(5,400))+list(primerange(1000,1400))+list(range(5000,5040)):
            n=least_minus(B,k,kind); tot+=1
            if n is None: none+=1; continue
            if not isprime(n): bad+=1; continue
            j=0; q=B
            while q<n: q=nextprime(q); j+=1
            idx[j]+=1
        s=sum(idx.values())
        print(f"{kind} k={k}: {tot} starts, output not prime: {bad}, no output: {none}; output is the j-th prime after the start: "+" ".join(f"j={j}:{idx[j]/s:.2f}" for j in sorted(idx)[:6]))
