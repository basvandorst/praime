#!/usr/bin/env python3
"""Ronde 5: afgeleide, concurrerende wetten, signalen, tegels, talstelsels (6 dec 2026)."""
import math, itertools, cmath
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
def factor(n):
    out=[]; x=n; p=2
    while p*p<=x:
        while x%p==0: out.append(p); x//=p
        p+=1
    if x>1: out.append(x)
    return out
def deriv(n):  # rekenkundige afgeleide: p'=1, (ab)'=a'b+ab'
    if n<2: return 0
    return sum(n//p for p in factor(n))
def sigma(n): return sum(d for d in range(1,n+1) if n%d==0)
def phi(n): return sum(1 for k in range(1,n+1) if math.gcd(k,n)==1)
def pq(n): fs=factor(math.isqrt(n)); return fs[0],fs[-1]

print("== A. Rekenkundige afgeleide: f = (√n)'/2 = n'/(4√n) ==")
for n,f in PAREN+[(1225,6)]:
    m=math.isqrt(n); print(f"  n={n}: (√n)'={deriv(m)} -> {deriv(m)//2} ; n'={deriv(n)} -> {deriv(n)//(4*m)}  (f={f})")

print("\n== B. Vier wetten die op de vijf paren samenvallen, maar uiteenlopen bij drie priemfactoren ==")
wetten={"additief (som priemfactoren)/4":lambda n: sum(factor(n))/4,
        "afgeleide (√n)'/2":lambda n: deriv(math.isqrt(n))/2,
        "delersom (σ(√n)−√n−1)/2":lambda n:(sigma(math.isqrt(n))-math.isqrt(n)-1)/2,
        "totiënt (√n+1−φ(√n))/2":lambda n:(math.isqrt(n)+1-phi(math.isqrt(n)))/2,
        "hyperbool: kleinste f met f²−√n kwadraat, f−b≥2":lambda n: next(k for k in range(math.isqrt(math.isqrt(n))+1, 10**6) if math.isqrt(k*k-math.isqrt(n))**2==k*k-math.isqrt(n) and k-math.isqrt(k*k-math.isqrt(n))>=2)}
for naam,w in wetten.items():
    print(f"  {naam:48s}: puzzel {[w(n) for n,_ in PAREN]}  | 11025=(3·5·7)² -> {w(11025)} | 50625=15⁴ -> {w(50625)} | 2025=45² -> {w(2025)}")

print("\n== C. Zweving: cos(pt)+cos(qt) = 2·cos(f t)·cos(b t); draagfrequentie f, omhullende b ==")
for n,f in PAREN:
    p,q=pq(n); b=(q-p)//2
    err=max(abs(math.cos(p*t)+math.cos(q*t)-2*math.cos(f*t)*math.cos(b*t)) for t in [i*0.0137 for i in range(1000)])
    print(f"  n={n}: p={p}, q={q}: draag {f}, omhullende {b}, max fout {err:.1e}")
print("  Polyritme p:q over één cyclus van √n tikken: aantal tikken waarop minstens één slag valt = 2f−1; DFT ervan heeft ook 2f−1 niet-nul coëfficiënten")
for n,f in PAREN:
    m=math.isqrt(n); x=[1 if math.gcd(k,m)>1 or k==0 else 0 for k in range(m)]
    X=[sum(x[k]*cmath.exp(-2j*math.pi*w*k/m) for k in range(m)) for w in range(m)]
    nz=sum(1 for v in X if abs(v)>1e-6)
    print(f"  n={n}: cyclus {m} tikken, slagen {sum(x)} = 2f−1={2*f-1}, niet-nul spectrum {nz}")

print("\n== D. Tegels: vierkant √n×√n betegeld met p×q-rechthoeken; de diagonaal snijdt 2f−1 tegels ==")
for n,f in PAREN:
    p,q=pq(n); m=p*q
    # raster: q kolommen van breedte p, p rijen van hoogte q; diagonaal y=x; tel bezochte cellen
    cells=set()
    steps=200000
    for i in range(steps+1):
        t=m*i/steps; cells.add((min(int(t//p),q-1),min(int(t//q),p-1)))
    print(f"  n={n}: {q} kolommen × {p} rijen, diagonaal snijdt {len(cells)} tegels = p+q−ggd = {p+q-1} = 2f−1")

print("\n== E. Algebraïsch getal s = √p+√q: s² = 2(f + n^¼); minimaalpolynoom x⁴ − 4f·x² + 4(f² − √n) ==")
for n,f in PAREN:
    p,q=pq(n); s=math.sqrt(p)+math.sqrt(q); m=p*q
    print(f"  n={n}: s²/2 − n^¼ = {s*s/2-n**0.25:.9f} ; s⁴−4f s²+4(f²−√n) = {s**4-4*f*s*s+4*(f*f-m):.1e} ; f = n^¼ + (√q−√p)²/2 = {n**0.25+(math.sqrt(q)-math.sqrt(p))**2/2:.9f}")

print("\n== F. Talstelsels: in welke grondtallen 1 < g < √n eindigt n op precies '00'? ==")
for n,f in PAREN:
    m=math.isqrt(n); gs=[g for g in range(2,m) if n%(g*g)==0]
    print(f"  n={n}: grondtallen {gs} -> som/2 = {sum(gs)/2}  (f={f})")

print("\n== H. √n als som van opeenvolgende gehele getallen (≥2 termen) ==")
for n,f in PAREN:
    m=math.isqrt(n); reps=[]
    for k in range(2,m+1):
        # k termen beginnend bij a: k*a + k(k-1)/2 = m
        num=m-k*(k-1)//2
        if num>0 and num%k==0: reps.append((k,num//k,num//k+k-1))
    print(f"  n={n}: {[(f'{k} termen', f'{a}..{z}', f'(k+midden)/2={(k+(a+z)/2)/2}') for k,a,z in reps]}")
