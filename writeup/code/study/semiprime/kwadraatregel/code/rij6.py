#!/usr/bin/env python3
"""Zesde rij 13225 -> 14: controle van alle regels en atypiciteit opnieuw."""
import math, itertools
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10),(13225,14),(43681,15)]
def is_sq(x): return x>=0 and math.isqrt(x)**2==x
def fb(n):
    m=math.isqrt(n); k=math.isqrt(m)+1
    while not is_sq(k*k-m): k+=1
    return k, math.isqrt(k*k-m)
print("== regels op zeven rijen ==")
for n,f in PAREN:
    m=math.isqrt(n); F,b=fb(n); c4=math.ceil(n**0.25-1e-9)
    print(f"  {n:>6} -> {f:>2}: √n={m:>3}={F-b}·{F+b}, hyperbool f={F} b={b}, stappen vanaf ⌈n^¼⌉={F-c4}, spreiding f−n^¼={f-n**0.25:.2f}")
print("\n== atypiciteit: spreiding f−n^¼ over alle (pq)² met pq < 230 ==")
primes=[p for p in range(3,230) if all(p%d for d in range(2,int(p**.5)+1))]
rows=sorted([((p*q),(p+q)//2,(p+q)/2-(p*q)**.5) for p,q in itertools.combinations(primes,2) if p*q<230], key=lambda r:r[2])
spr=[r[2] for r in rows]; med=spr[len(spr)//2]
print(f"  {len(rows)} getallen; mediaan {med:.2f}; kwartielen {spr[len(spr)//4]:.2f} / {spr[3*len(spr)//4]:.2f}; max {spr[-1]:.2f} ({rows[-1][0]})")
for n,f in PAREN:
    d=f-n**0.25; rang=sum(1 for s in spr if s<d)
    print(f"  {n:>6}: spreiding {d:.2f} -> percentiel {100*rang/len(spr):.0f}%")
print("\n== additiviteit met zeven rijen: welke rijen volgen uit andere? ==")
N=[n for n,_ in PAREN]; F=[f for _,f in PAREN]
from fractions import Fraction as Fr
for i in range(7):
    hits=[(N[j],N[k],N[l]) for j,k,l in itertools.permutations([x for x in range(7) if x!=i],3) if j<k and Fr(N[j]*N[k],N[l])==N[i]]
    print(f"  {N[i]}: {'afleidbaar uit '+str(hits[0]) if hits else 'niet afleidbaar (unieke factor)'}")
