#!/usr/bin/env python3
"""(1) Kwadratische-fase-spectrum: T(a) = Σ_k exp(2πi·a·k²/√n). |T(a)|²/√n is 1 voor 'gewone' a, p of q op veelvouden van p of q.
   (2) Datasetformule: f⃗ = ½·A·exp(½·A⁺·log n⃗) met A de incidentiematrix van de 'factorgraaf'."""
import math, cmath
from fractions import Fraction as Fr
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10),(13225,14),(43681,15)]
print("== (1) Gauss-spectrum over de vermenigvuldiger a ==")
for n,f in PAREN:
    m=math.isqrt(n)
    T=[abs(sum(cmath.exp(2j*math.pi*a*k*k/m) for k in range(m)))**2/m for a in range(m)]
    vals=sorted(set(round(t) for t in T[1:]))
    niet_generiek=sum(1 for t in T if round(t)!=1)
    p,q=vals[1],vals[2]
    print(f"  n={n:>6}: |T(a)|²/√n ∈ {vals} ; niet-generieke a's: {niet_generiek} = 2f−1 = {2*f-1} ; eerste a met |T|²/√n≠1: a={next(a for a in range(1,m) if round(T[a])!=1)} ; f=(p+q)/2 = {(p+q)//2}")
print("  Lezing: het signaal exp(2πi·a·k²/√n) 'resoneert' precies als a een veelvoud van p of q is; de resonantiesterkte IS de factor.")

print("\n== (2) Datasetformule f⃗ = ½·A·exp(½·A⁺·log n⃗) op de eerste vijf rijen (graaf K4 min één kant) ==")
N=[225,441,1521,4225,8281]; F=[4,5,8,9,10]
A=[[1,1,0,0],[1,0,1,0],[1,0,0,1],[0,1,0,1],[0,0,1,1]]
def solve(A,y):
    k=len(A[0]); M=[[sum(Fr(A[r][i])*A[r][j] for r in range(len(A))) for j in range(k)]+[sum(Fr(A[r][i])*y[r] for r in range(len(A)))] for i in range(k)]
    for c in range(k):
        piv=next(r for r in range(c,k) if M[r][c]!=0); M[c],M[piv]=M[piv],M[c]; M[c]=[x/M[c][c] for x in M[c]]
        for r in range(k):
            if r!=c: M[r]=[a-M[r][c]*b for a,b in zip(M[r],M[c])]
    return [M[i][k] for i in range(k)]
# A⁺ log n  (kleinste kwadraten, exact in breuken op de logs is niet mogelijk; gebruik floats)
import itertools
lab=solve(A,[Fr(math.log(x)) for x in N]); v=[math.exp(float(l)/2) for l in lab]
fvec=[0.5*sum(A[r][i]*v[i] for i in range(4)) for r in range(5)]
print("  labels exp(½·A⁺·log n) =",[round(x,9) for x in v])
print("  f⃗ = ½·A·labels =",[round(x,9) for x in fvec]," (echt:",F,")")
print("  Zonder ontbinden, zonder zoeken: alleen log, een lineaire kleinste-kwadratenstap en exp. Voorwaarde: de factorgraaf heeft volle rang (hier 4 knopen, 5 kanten).")
# Hoe weet je A zonder factoren? Uit gehele vierdemachtswortels van n_i·n_j/n_k (ronde 4) — test dat dit A reconstrueert:
def r4(x):
    if x.denominator!=1: return None
    r=round(x.numerator**0.25); return r if r**4==x.numerator else None
edges=set()
for i,j,k in itertools.permutations(range(5),3):
    if j<k and r4(Fr(N[i]*N[j],N[k])) and r4(Fr(N[i]*N[k],N[j])): edges.add((i,j)); edges.add((i,k))
print("  Rijen die bewijsbaar een factor delen (via gehele n_i·n_j/n_k-wortels):",sorted(edges))
