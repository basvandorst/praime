#!/usr/bin/env python3
"""Ronde 6: munten, biljart, roosterpaden, ellips, knopen, vouw (6 dec 2026)."""
import math, itertools
from math import comb
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
def factor(n):
    out=[]; x=n; p=2
    while p*p<=x:
        while x%p==0: out.append(p); x//=p
        p+=1
    if x>1: out.append(x)
    return out
def pq(n): fs=factor(math.isqrt(n)); return fs[0],fs[-1]

print("== A. Muntenprobleem: grootste bedrag dat NIET met munten p en q te betalen is = √n − 2f ==")
for n,f in PAREN:
    p,q=pq(n); m=p*q
    betaalbaar=[any((N-a*p)%q==0 for a in range(N//p+1)) for N in range(2*m)]
    frob=max(N for N in range(2*m) if not betaalbaar[N]); gaps=sum(1 for N in range(1,2*m) if not betaalbaar[N])
    print(f"  n={n}: munten {p},{q}: grootste onbetaalbare {frob} = √n−2f = {m-2*f}; aantal onbetaalbare bedragen {gaps} = (√n−2f+1)/2 = {(m-2*f+1)//2}")

print("\n== B. Pick: driehoek (0,0),(p,0),(0,q): oppervlakte √n/2, randpunten 2f+1, binnenpunten (√n−2f+1)/2 ==")
for n,f in PAREN:
    p,q=pq(n)
    rand=sum(1 for x in range(p+1) for y in range(q+1) if (x==0 or y==0 or x*q+y*p==p*q))
    binnen=sum(1 for x in range(1,p) for y in range(1,q) if x*q+y*p<p*q)
    print(f"  n={n}: randpunten {rand} = 2f+1 = {2*f+1}; binnenpunten {binnen} = {(p*q-2*f+1)//2}  (= aantal onbetaalbare bedragen)")

print("\n== C. Biljart: bal onder 45° uit een hoek van een p×q-tafel; stuit 2f−2 keer vóór de volgende hoek en bezoekt √n cellen ==")
for n,f in PAREN:
    p,q=pq(n)
    x=y=0; dx=dy=1; bounces=0; cells=set()
    while True:
        cells.add((x,y)); x+=dx; y+=dy
        hit=False
        if x in (0,p): dx=-dx; hit=True
        if y in (0,q): dy=-dy; hit=True
        if (x in (0,p)) and (y in (0,q)): break
        if hit: bounces+=1
    print(f"  n={n}: tafel {p}×{q}: {bounces} stuiten = 2f−2 = {2*f-2}; {len(cells)} cellen = √n = {p*q}")

print("\n== D. Rationale Catalan-getallen: roosterpaden onder de diagonaal van p×q = C(2f, p)/(2f) ==")
def paden(p,q):
    # paden van (0,0) naar (p,q) met stappen R/U die strikt onder de lijn blijven (behalve eindpunten): y*p < x*q voor tussenpunten
    from functools import lru_cache
    @lru_cache(None)
    def g(x,y):
        if (x,y)==(p,q): return 1
        if (x,y)!=(0,0) and y*p>=x*q: return 0
        return (g(x+1,y) if x<p else 0)+(g(x,y+1) if y<q else 0)
    return g(0,0)
for n,f in PAREN:
    p,q=pq(n); print(f"  n={n}: paden {paden(p,q)} ; C({2*f},{p})/{2*f} = {comb(2*f,p)//(2*f)} (deelbaar: {comb(2*f,p)%(2*f)==0})")

print("\n== E. Ellips: halve assen f en b, brandpuntsafstand c = n^¼, excentriciteit = GM/AM ==")
for n,f in PAREN:
    p,q=pq(n); b=(q-p)//2
    print(f"  n={n}: assen {f},{b}: c=√(f²−b²)={math.sqrt(f*f-b*b):.4f} = n^¼={n**0.25:.4f}; e={n**0.25/f:.4f} = GM/AM={math.sqrt(p*q)/f:.4f}")

print("\n== F. Torusknoop T(p,q): geslacht (p−1)(q−1)/2 = (√n−2f+1)/2; kruisingsgetal p(q−1) = √n − p ==")
for n,f in PAREN:
    p,q=pq(n); print(f"  n={n}: T({p},{q}): geslacht {(p-1)*(q-1)//2} = {(p*q-2*f+1)//2}; kruisingen {p*(q-1)}; Alexander-graad {(p-1)*(q-1)} = √n−2f+1 = {p*q-2*f+1}")

print("\n== G. De vouw: Jacobiaan van (p,q) -> (n,f) is pq(q−p) = 2b√n; nul op p=q ==")
for n,f in PAREN:
    p,q=pq(n); b=(q-p)//2
    J=(2*p*q*q)*0.5-(2*p*p*q)*0.5
    print(f"  n={n}: J = {J:.0f} = 2b√n = {2*b*math.isqrt(n)}")
print("  Het beeld van de diagonaal p=q is de kromme f = n^¼ (de vouwlijn); elk (n,f) boven de vouw heeft precies één voorbeeld met p<q.")

print("\n== H. Cyclische groep Z_√n: elementen die noch 0 noch voortbrenger zijn: 2f−2 ==")
for n,f in PAREN:
    m=math.isqrt(n); c=sum(1 for k in range(1,m) if math.gcd(k,m)>1); print(f"  n={n}: {c} = 2f−2 = {2*f-2}; ondergroepen: {sum(1 for d in range(1,m+1) if m%d==0)}")
