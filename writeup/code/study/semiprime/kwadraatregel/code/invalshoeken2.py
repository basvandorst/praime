#!/usr/bin/env python3
"""Ronde 3: nog meer invalshoeken, numeriek getoetst (6 dec 2026)."""
import math, itertools, random
from fractions import Fraction as Fr
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
def is_sq(x): return x>=0 and math.isqrt(x)**2==x
def fb(n):
    m=math.isqrt(n)
    for b in range(0,m):
        if is_sq(m+b*b) and math.isqrt(m+b*b)-b>=2: return math.isqrt(m+b*b), b
primes=[p for p in range(3,60) if all(p%d for d in range(2,int(p**.5)+1))]
CTRL=[((p*q)**2,(p+q)//2,(q-p)//2) for p,q in itertools.combinations(primes,2)]

print("== A. Raaklijnen aan de parabool y = sqrt(x): punt (sqrt n, f) ligt op raaklijn in x = p^2 ==")
for n,f in PAREN:
    m=math.isqrt(n); F,b=fb(n); p,q=F-b,F+b
    for t in (p,q):
        # raaklijn in x=t^2: y = x/(2t) + t/2
        assert Fr(m,2*t)+Fr(t,2)==f
    print(f"  n={n}: (√n,f)=({m},{f}) ligt op raaklijn in x={p}²: y=x/{2*p}+{p}/2  én op raaklijn in x={q}²: y=x/{2*q}+{q}/2")

print("\n== B. Thales: halve cirkel met straal f, voetpunt op afstand b van het middelpunt, hoogte = n^(1/4) ==")
for n,f in PAREN:
    F,b=fb(n); print(f"  n={n}: straal {f}, verschuiving {b}, hoogte² = {f*f-b*b} = √n ✓" if f*f-b*b==math.isqrt(n) else "FOUT")

print("\n== C. Congruenties: n ≡ b⁴ (mod f²) en n ≡ f⁴ (mod b²) ==")
for n,f in PAREN:
    F,b=fb(n); print(f"  n={n}: n mod f² = {n%(f*f)} = {b}⁴ mod {f*f} = {b**4%(f*f)} ; n mod b² = {n%(b*b) if b else '-'} = f⁴ mod b² = {f**4%(b*b) if b else '-'}")
ok=all(n%(f*f)==b**4%(f*f) and (b==0 or n%(b*b)==f**4%(b*b)) for n,f,b in CTRL); print("  controleset:",ok)
# Hoe vaak is 'n mod f² is een vierde macht' al voldoende als test, zoekend vanaf ceil(n^1/4)?
vals=0; tot=0
for n,f,b in CTRL:
    for k in range(math.isqrt(math.isqrt(n))+1, f):
        r=n%(k*k); c=round(r**0.25)
        if c**4==r: vals+=1
    tot+=1
print(f"  valse alarmen van de zwakke test (n mod f² vierde macht) op {tot} getallen: {vals}")

print("\n== D. Hyperbolische hoek: f = n^(1/4)·cosh θ, b = n^(1/4)·sinh θ, θ = ½ ln(q/p) ==")
for n,f in PAREN:
    F,b=fb(n); p,q=F-b,F+b; th=0.5*math.log(q/p); r=n**0.25
    print(f"  n={n}: θ={th:.4f}, n^¼·cosh θ={r*math.cosh(th):.6f}, n^¼·sinh θ={r*math.sinh(th):.6f}")

print("\n== E. Kans: P(ggd(x,n)>1) voor x in [1,n] = P(ggd(x,√n)>1) voor x in [1,√n] = (2f−1)/√n ==")
random.seed(1)
for n,f in PAREN:
    m=math.isqrt(n)
    exact_m=sum(1 for x in range(1,m+1) if math.gcd(x,m)>1)/m
    exact_n=sum(1 for x in range(1,n+1) if math.gcd(x,n)>1)/n
    N=200000; est=sum(1 for _ in range(N) if math.gcd(random.randint(1,n),n)>1)/N
    print(f"  n={n}: (2f−1)/√n={(2*f-1)/m:.5f}  exact over √n: {exact_m:.5f}  exact over n: {exact_n:.5f}  steekproef(200k): {est:.4f} -> f≈{(m*est+1)/2:.2f}")

print("\n== F. Polynoom in n en f met begrensde spreiding B: P_B(n,f) = Π_{b=1..B} ((f²−b²)² − n) ==")
B=5
def P(n,f): return math.prod((f*f-b*b)**2-n for b in range(1,B+1))
print("  P_5(n,f) op de 5 paren:", [P(n,f) for n,f in PAREN])
# unieke wortel f ≥ ceil(n^1/4) ?
for n,f in PAREN:
    roots=[k for k in range(1,200) if P(n,k)==0]; print(f"  n={n}: gehele wortels van P_5(n,·): {roots}")
print("  graad in f:",4*B," graad in n:",B)

print("\n== G. Chebyshev: p^k + q^k = 2·n^(k/4)·T_k(f/n^(1/4)) ==")
def T(k,x):
    a,b=1,x
    for _ in range(k): a,b=b,2*x*b-a
    return a
for n,f in PAREN[:3]:
    F,b=fb(n); p,q=F-b,F+b; r=n**0.25
    print(f"  n={n}:", [(p**k+q**k, round(2*r**k*T(k,f/r),6)) for k in (1,2,3,4)])

print("\n== H. Twee zoekrichtingen: in f vanaf ⌈n^¼⌉ (≈ b²/(2n^¼) stappen) of in b vanaf 0 (b stappen) ==")
for n,f in PAREN:
    F,b=fb(n); c4=math.ceil(n**0.25-1e-9)
    print(f"  n={n}: f-richting {f-c4} stappen (schatting {b*b/(2*n**0.25):.2f}), b-richting {b} stappen; decodeer b uit f: √(2n^¼(f−n^¼))={math.sqrt(max(0,2*n**0.25*(f-n**0.25))):.2f}")
cross=sum(1 for n,f,b in CTRL if (f-math.ceil(n**0.25-1e-9))<b); print(f"  controleset: f-richting wint in {cross} van {len(CTRL)} gevallen")

print("\n== I. Som van wortels van kwadratische delers: f = (Σ_{d²|n} d − √n − 1)/2 ==")
for n,f in PAREN:
    s=sum(d for d in range(1,math.isqrt(n)+1) if n%(d*d)==0); print(f"  n={n}: Σ={s} -> f={(s-math.isqrt(n)-1)//2}")

print("\n== K. Wat past in het gat tussen 441 en 1521? ==")
for m in range(22,39):
    n=m*m; r=fb(n)
    if r: print(f"  {n} = {m}² -> f={r[0]} (√n = {r[0]-r[1]}·{r[0]+r[1]})")
