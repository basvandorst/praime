#!/usr/bin/env python3
"""Ronde 8: mediaan van delers, geheeltalligheidskloof, inversie, harmonische conjugaten, kettingen (6 dec 2026)."""
import math, itertools
from math import comb
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
def divisors(n): return [d for d in range(1,n+1) if n%d==0]
def factor(n):
    out=[]; x=n; p=2
    while p*p<=x:
        while x%p==0: out.append(p); x//=p
        p+=1
    if x>1: out.append(x)
    return out
def pq(n): fs=factor(math.isqrt(n)); return fs[0],fs[-1]
def median(xs):
    xs=sorted(xs); k=len(xs); return (xs[k//2-1]+xs[k//2])/2 if k%2==0 else xs[k//2]

print("== A. Statistiek op de delers ==")
for n,f in PAREN:
    m=math.isqrt(n); D=divisors(m); Dn=divisors(n); sq=[d for d in Dn if math.isqrt(d)**2==d]
    print(f"  n={n}: delers van √n {D}: mediaan {median(D)} (=f), middenbereik {(1+m)/2} (=triviale Fermat), gemiddelde {sum(D)/4} = (middenbereik+mediaan)/2 = {((1+m)/2+median(D))/2}")
    print(f"           delers van n: mediaan {median(Dn)} = √n ; kwadratische delers {sq}: mediaan {median(sq)} = 2f²−√n = {2*f*f-m}")

print("\n== B. Optimalisatie: min x+y bij xy = √n. LP-relaxatie 2n^¼, geheeltallig (priem) optimum 2f; kloof (√q−√p)² ==")
for n,f in PAREN:
    p,q=pq(n); m=p*q
    best=min(x+m//x for x in range(2,m) if m%x==0)
    print(f"  n={n}: LP {2*n**0.25:.4f}, IP {best} = 2f, kloof {best-2*n**0.25:.4f} = (√q−√p)² = {(math.sqrt(q)-math.sqrt(p))**2:.4f}; Lagrange-multiplicator bij max xy met x+y=2f: λ = {f}")

print("\n== C. Inversie in de cirkel met straal n^¼: p <-> q; cirkel (middelpunt f, straal b) staat er loodrecht op ==")
for n,f in PAREN:
    p,q=pq(n); r2=math.sqrt(n); b=(q-p)//2
    print(f"  n={n}: inversie x -> √n/x: {p} -> {r2/p:.1f}, {q} -> {r2/q:.1f}; loodrecht: f² = b² + (n^¼)²: {f*f} = {b*b + math.isqrt(n)} ✓")

print("\n== D. Projectief: harmonische conjugaten t.o.v. het paar {p,q}: van ∞ is dat f, van 0 is dat √n/f ==")
def cross(a,b,c,d):  # (a,b;c,d) = (c-a)(d-b)/((c-b)(d-a)), d=inf toegestaan
    if d==math.inf: return (c-a)/(c-b)
    return (c-a)*(d-b)/((c-b)*(d-a))
for n,f in PAREN:
    p,q=pq(n); h0=2*p*q/(p+q)
    print(f"  n={n}: (p,q;f,∞) = {cross(p,q,f,math.inf):.3f} ; (p,q;0,√n/f) = {cross(p,q,0,h0):.3f}  (−1 = harmonisch) ; √n/f = {h0:.4f}")

print("\n== E. Cyclisch lemma: binaire kettingen met p zwarte en q witte kralen = C(2f,p)/(2f) = Lyndon-woorden = Catalan(p,q) ==")
def necklaces(p,q):
    L=p+q; seen=set(); cnt=0
    for bits in itertools.combinations(range(L),p):
        w=[0]*L
        for i in bits: w[i]=1
        canon=min(tuple(w[i:]+w[:i]) for i in range(L))
        if canon not in seen: seen.add(canon); cnt+=1
    return cnt
for n,f in PAREN[:4]:
    p,q=pq(n); print(f"  n={n}: kettingen {necklaces(p,q)} = C({2*f},{p})/{2*f} = {comb(2*f,p)//(2*f)}")

print("\n== F. Rechthoek-isoperimetrie: alle rechthoeken met gehele zijden en oppervlakte √n; omtrekken 2(d + √n/d) ==")
for n,f in PAREN:
    m=math.isqrt(n); oms=sorted({2*(d+m//d) for d in divisors(m)})
    print(f"  n={n}: omtrekken {oms}: kleinste {oms[0]} = 4f, grootste {oms[-1]} = 2(√n+1); vierkant met gelijke omtrek als de kleinste: zijde {oms[0]//4} = f")
