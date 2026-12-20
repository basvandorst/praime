#!/usr/bin/env python3
"""Ronde 7: grafen, Kepler, lens/weerstand, het ene polynoom, delersrooster (6 dec 2026)."""
import math, itertools
from math import comb, factorial
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
def factor(n):
    out=[]; x=n; p=2
    while p*p<=x:
        while x%p==0: out.append(p); x//=p
        p+=1
    if x>1: out.append(x)
    return out
def pq(n): fs=factor(math.isqrt(n)); return fs[0],fs[-1]
def sigma(n): return sum(d for d in range(1,n+1) if n%d==0)
def phi(n): return sum(1 for k in range(1,n+1) if math.gcd(k,n)==1)

print("== A. Volledig bipartiete graaf K_{p,q}: √n kanten, 2f knopen, spectraalstraal n^¼ ==")
for n,f in PAREN:
    p,q=pq(n); V=p+q
    A=[[0]*V for _ in range(V)]
    for i in range(p):
        for j in range(p,V): A[i][j]=A[j][i]=1
    E=sum(map(sum,A))//2
    v=[1]*p+[0]*q
    Av=[sum(A[i][k]*v[k] for k in range(V)) for i in range(V)]; AAv=[sum(A[i][k]*Av[k] for k in range(V)) for i in range(V)]
    lam2=AAv[0]/v[0]
    print(f"  n={n}: K_{{{p},{q}}}: kanten {E} = √n {p*q}; knopen {V} = 2f {2*f}; A²v = {lam2:.0f}·v -> λ_max = {math.sqrt(lam2):.4f} = n^¼ {n**0.25:.4f}")

print("\n== B. Torengraaf op een p×q-bord: √n velden, elke toren bestrijkt 2f−2 velden ==")
for n,f in PAREN:
    p,q=pq(n); deg=(p-1)+(q-1); print(f"  n={n}: bord {p}×{q}: {p*q} velden = √n; graad {deg} = 2f−2 = {2*f-2}; kanten {p*q*deg//2} = √n(f−1) = {p*q*(f-1)}")

print("\n== C. Kepler: perihelium p, aphelium q -> halve lange as f, halve korte as n^¼, brandpuntsafstand b ==")
for n,f in PAREN:
    p,q=pq(n); a=(p+q)/2; bk=math.sqrt(p*q); c=(q-p)/2
    print(f"  n={n}: a={a} (=f), b_as={bk:.4f} (=n^¼ {n**0.25:.4f}), c={c}; check a²=b²+c²: {a*a:.1f} = {bk*bk+c*c:.1f}; omlooptijd ∝ f^1.5 = {f**1.5:.2f}")

print("\n== D. Lens / weerstanden: serie 2f, parallel √n/(2f); product serie×parallel = √n ==")
for n,f in PAREN:
    p,q=pq(n); ser=p+q; par=p*q/(p+q)
    print(f"  n={n}: serie {ser} = 2f; parallel {par:.4f} = √n/(2f) = {p*q/(2*f):.4f}; serie×parallel = {ser*par:.1f} = √n; brandpuntsafstand lens 1/F=1/p+1/q -> F={par:.4f}")

print("\n== E. Eén polynoom g(x) = x² − 2f·x + √n: g(−1) = σ(√n), g(0) = √n, g(1) = φ(√n)  =>  f = (σ(√n) − φ(√n))/4 ==")
for n,f in PAREN:
    m=math.isqrt(n); g=lambda x: x*x-2*f*x+m
    print(f"  n={n}: g(−1)={g(-1)} σ={sigma(m)} | g(0)={g(0)} | g(1)={g(1)} φ={phi(m)} | (σ−φ)/4 = {(sigma(m)-phi(m))/4}")
print("  Ook voor n zelf: σ(n) − φ(n) = ?  (n = p²q²)")
for n,f in PAREN:
    m=math.isqrt(n); print(f"  n={n}: (σ(n) − φ(n)) = {sigma(n)-phi(n)} ; 2f(√n+1)+... controle: σ(n)−φ(n) − (4f²+2f(√n+1)+√n−1)... = {sigma(n)-phi(n)-( (m*m-m+1+2*f*(m+1)+4*f*f) - m*(m-2*f+1))}")

print("\n== F. Delersrooster van n = p²q² (3×3): rangsommen ==")
for n,f in PAREN:
    p,q=pq(n); ranks={}
    for i in range(3):
        for j in range(3): ranks[i+j]=ranks.get(i+j,0)+p**i*q**j
    print(f"  n={n}: rangsommen {[ranks[r] for r in range(5)]} ; rang 1 = 2f = {2*f}; rang 2 = 4f²−√n = {4*f*f-p*q}; rang 3 = 2f·√n = {2*f*p*q}")

print("\n== G. Torenpolynoom van het p×q-bord: coëfficiënt x¹ = √n, x² = √n·g met g = (√n−2f+1)/2 ==")
for n,f in PAREN:
    p,q=pq(n); r=[comb(p,k)*comb(q,k)*factorial(k) for k in range(min(p,q)+1)]
    print(f"  n={n}: torenpolynoom {r} ; r1={r[1]} = √n ; r2={r[2]} = √n·g = {p*q*((p*q-2*f+1)//2)}")

print("\n== H. Parallelle-assenstelling: p² + q² = 2f² + 2b² (twee eenheidsmassa's op p en q) ==")
for n,f in PAREN:
    p,q=pq(n); b=(q-p)//2; print(f"  n={n}: p²+q² = {p*p+q*q} = 2f²+2b² = {2*f*f+2*b*b} = 4f²−2√n = {4*f*f-2*p*q}")
