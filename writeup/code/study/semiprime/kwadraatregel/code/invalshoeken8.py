#!/usr/bin/env python3
"""Ronde 9: 4D-doos, machtsgemiddelden, U-kromme, FFT-kosten, Grassmanniaan (6 dec 2026)."""
import math, itertools, cmath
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

print("== A. De 4D-doos met zijden (p,p,q,q): volume n; k-volumes van de rand ==")
for n,f in PAREN:
    p,q=pq(n); s=(p,p,q,q); m=p*q
    tot=[2**(4-k)*sum(math.prod(s[i] for i in S) for S in itertools.combinations(range(4),k)) for k in range(5)]
    print(f"  n={n}: hoekpunten {tot[0]}, ribben {tot[1]} = 32f = {32*f}, 2-vlakken {tot[2]} = 16f²+8√n = {16*f*f+8*m}, 3-rand {tot[3]} = 8f√n = {8*f*m}, volume {tot[4]} = n")
print("  => f = (3-dimensionale rand)/(8√n); de 4-kubus met hetzelfde volume heeft ribbentotaal 32·n^¼ ≤ 32f")

print("\n== B. Machtsgemiddelden M_r(p,q) = ((p^r+q^r)/2)^(1/r): één curve door p, √n/f, n^¼, f, q ==")
for n,f in PAREN:
    p,q=pq(n)
    M=lambda r: math.sqrt(p*q) if r==0 else ((p**r+q**r)/2)**(1/r)
    print(f"  n={n}: r=−∞:{p}  r=−1:{M(-1):.4f} (=√n/f {p*q/f:.4f})  r=0:{M(0):.4f} (=n^¼)  r=1:{M(1):.1f} (=f)  r=2:{M(2):.4f} (=√(2f²−√n) {math.sqrt(2*f*f-p*q):.4f})  r=+∞:{q}")

print("\n== C. De U-kromme h(x) = x + √n/x: minimum 2n^¼ in x = n^¼; laagste niveau door twee gehele punten > 1 is 2f ==")
for n,f in PAREN:
    m=math.isqrt(n)
    levels=sorted({x+m//x for x in range(2,m) if m%x==0})
    print(f"  n={n}: h({pq(n)[0]}) = h({pq(n)[1]}) = {levels[0]} = 2f; minimum {2*n**0.25:.4f}; alle gehele niveaus: {levels} (+ triviaal {m+1})")

print("\n== D. FFT: naïeve DFT van lengte √n kost n vermenigvuldigingen; priemfactor-FFT (Good–Thomas) kost √n·(p+q) = 2f·√n ==")
def dft(x):
    N=len(x); return [sum(x[k]*cmath.exp(-2j*math.pi*j*k/N) for k in range(N)) for j in range(N)], N*N
def pfa(x,p,q):
    N=p*q; ops=0
    # CRT-indexering: k = (k1*q*q_inv + k2*p*p_inv) mod N ; uitvoer j = (j1*q + j2*p) mod N (Good–Thomas)
    qi=pow(q,-1,p); pi=pow(p,-1,q)
    X=[0]*N
    A=[[x[(k1*q*qi + k2*p*pi)%N] for k2 in range(q)] for k1 in range(p)]
    # p DFT's van lengte q over k2
    B=[]
    for k1 in range(p):
        row,c=dft(A[k1]); ops+=c; B.append(row)
    # q DFT's van lengte p over k1
    for j2 in range(q):
        col,c=dft([B[k1][j2] for k1 in range(p)]); ops+=c
        for j1 in range(p): X[(j1*q + j2*p)%N]=col[j1]
    return X, ops
import random
random.seed(3)
for n,f in PAREN:
    p,q=pq(n); N=p*q; x=[complex(random.random(),random.random()) for _ in range(N)]
    X1,c1=dft(x); X2,c2=pfa(x,p,q); err=max(abs(a-b) for a,b in zip(X1,X2))
    print(f"  n={n}: naïef {c1} = n ; PFA {c2} = 2f√n = {2*f*N} ; versnelling {c1/c2:.4f} = √n/(2f) ; max fout {err:.1e}")

print("\n== E. Grassmanniaan Gr(p, 2f): dimensie p(2f−p) = √n; Euler-karakteristiek C(2f,p) = aantal Young-diagrammen in de p×q-doos ==")
def young(p,q):
    # aantal roosterpaden (0,0)->(p,q) = aantal Young-diagrammen in p×q doos
    from functools import lru_cache
    @lru_cache(None)
    def g(x,y): return 1 if (x,y)==(p,q) else (g(x+1,y) if x<p else 0)+(g(x,y+1) if y<q else 0)
    return g(0,0)
for n,f in PAREN:
    p,q=pq(n); print(f"  n={n}: Gr({p},{2*f}): dim {p*(2*f-p)} = √n {p*q}; χ = C({2*f},{p}) = {comb(2*f,p)} = Young-diagrammen {young(p,q)}")

print("\n== F. Tweelichamenprobleem: massa's p en q -> totale massa 2f, gereduceerde massa √n/(2f); product √n ==")
for n,f in PAREN:
    p,q=pq(n); mu=p*q/(p+q); print(f"  n={n}: M={p+q}=2f, μ={mu:.4f}=√n/(2f), M·μ={mu*(p+q):.1f}=√n")

print("\n== G. Kwadratische vorm Q(x,y) = f·x² + 2b·xy + f·y²: discriminant 4b²−4f² = −4√n; Q(1,−1) = 2p, Q(1,1) = 2q ==")
for n,f in PAREN:
    p,q=pq(n); b=(q-p)//2; Q=lambda x,y: f*x*x+2*b*x*y+f*y*y
    print(f"  n={n}: disc {4*b*b-4*f*f} = −4√n {-4*p*q}; Q(1,−1)={Q(1,-1)}=2p, Q(1,1)={Q(1,1)}=2q, Q(1,0)={Q(1,0)}=f")
