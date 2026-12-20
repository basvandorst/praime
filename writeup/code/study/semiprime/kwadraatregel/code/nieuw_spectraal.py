#!/usr/bin/env python3
"""Spectrale lezing: signaal s(k) = Jacobi-symbool (k | √n), k = 0..√n−1. Aantal frequenties waar het spectrum nul is = 2f−1."""
import math, cmath
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10),(13225,14),(43681,15)]
def jacobi(a,n):
    a%=n; r=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5): r=-r
        a,n=n,a
        if a%4==3 and n%4==3: r=-r
        a%=n
    return r if n==1 else 0
def fft(x):
    N=len(x)
    if N==1: return x
    if N%2: return [sum(x[k]*cmath.exp(-2j*math.pi*j*k/N) for k in range(N)) for j in range(N)]
    E=fft(x[0::2]); O=fft(x[1::2])
    return [E[k%(N//2)]+cmath.exp(-2j*math.pi*k/N)*O[k%(N//2)] for k in range(N)]
for n,f in PAREN:
    m=math.isqrt(n); s=[jacobi(k,m) for k in range(m)]
    X=[sum(s[k]*cmath.exp(-2j*math.pi*w*k/m) for k in range(m)) for w in range(m)] if m<400 else None
    if X is None:
        # directe DFT is O(m²); voor m=209 nog prima, dus altijd direct
        X=[sum(s[k]*cmath.exp(-2j*math.pi*w*k/m) for k in range(m)) for w in range(m)]
    mags=[abs(v) for v in X]; nul=sum(1 for v in mags if v<1e-6); nz=[v for v in mags if v>=1e-6]
    print(f"n={n:>6}: signaal lengte √n={m}, stille frequenties {nul} = 2f−1 = {2*f-1} -> f={(nul+1)//2}; overige amplitudes alle {min(nz):.4f}..{max(nz):.4f} = n^¼ {n**0.25:.4f}")
print("stille frequenties = veelvouden van p of q; dus f = (stiltes+1)/2. Kosten: O(√n·log √n) met FFT — niet sneller dan proefdeling, maar een ander soort 'formule'.")
