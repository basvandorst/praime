#!/usr/bin/env python3
"""Ronde 4: de dataset als geheel, additiviteit, omgekeerde puzzel (6 dec 2026)."""
import math, itertools
from fractions import Fraction as Fr
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
N=[n for n,_ in PAREN]; F=[f for _,f in PAREN]
def root4(x):  # exacte vierdemachtswortel van een rationaal getal, of None
    if x.denominator!=1: return None
    r=round(x.numerator**0.25)
    return r if r**4==x.numerator else None

print("== 1. Multiplicatieve relatie in de invoer, additieve in de uitvoer ==")
for (i,j),(k,l) in itertools.combinations(itertools.combinations(range(5),2),2):
    if len({i,j,k,l})==4 and N[i]*N[j]==N[k]*N[l]:
        print(f"  {N[i]}·{N[j]} = {N[k]}·{N[l]} = {N[i]*N[j]}   en   {F[i]}+{F[j]} = {F[k]}+{F[l]} = {F[i]+F[j]}")
print("  => de uitvoer gedraagt zich als een logaritme: product van invoer <-> som van uitvoer")

print("\n== 2. Redundantie: elke rij voorspelbaar uit de andere? n_i = n_j·n_k/n_l, f_i = f_j+f_k−f_l ==")
for i in range(5):
    for j,k,l in itertools.permutations([x for x in range(5) if x!=i],3):
        if j<k and Fr(N[j]*N[k],N[l])==N[i]:
            print(f"  rij {N[i]}→{F[i]}: {N[j]}·{N[k]}/{N[l]} = {N[i]}, {F[j]}+{F[k]}−{F[l]} = {F[j]+F[k]-F[l]}")

print("\n== 3. Driehoeksformule zonder ontbinden: f(n_i) = ½[(n_i n_j/n_k)^¼ + (n_i n_k/n_j)^¼] ==")
for i,j,k in itertools.permutations(range(5),3):
    if j<k:
        a=root4(Fr(N[i]*N[j],N[k])); b=root4(Fr(N[i]*N[k],N[j]))
        if a and b: print(f"  n={N[i]}: ({N[i]}·{N[j]}/{N[k]})^¼={a}, ({N[i]}·{N[k]}/{N[j]})^¼={b} -> f={(a+b)//2} (echt {F[i]})")

print("\n== 4. Het gat tussen 441 en 1521 via additiviteit (geen ontbinding) ==")
for (j,k,l) in itertools.permutations(range(5),3):
    if j<k:
        x=Fr(N[j]*N[k],N[l])
        if x.denominator==1 and 441<x<1521: print(f"  {N[j]}·{N[k]}/{N[l]} = {x} -> f = {F[j]}+{F[k]}−{F[l]} = {F[j]+F[k]-F[l]}")

print("\n== 5. Lineair stelsel: 2f = som van twee knooppuntlabels; log n = 2(log a + log b) ==")
# Graaf: knopen = onbekende labels; welke rijen delen een knoop? Af te lezen uit gehele 4e-machtswortels van n_i n_j / n_k.
# Oplossen van 5 vergelijkingen a+b=8, a+c=10, a+d=16, b+d=18, c+d=20 (incidentie uit stap 3)
def solve(A,y):
    # kleinste-kwadraten exact: (A^T A) v = A^T y met breuken
    n=len(A[0]); M=[[sum(Fr(A[r][i])*A[r][j] for r in range(len(A))) for j in range(n)]+[sum(Fr(A[r][i])*y[r] for r in range(len(A)))] for i in range(n)]
    for c in range(n):
        piv=next(r for r in range(c,n) if M[r][c]!=0); M[c],M[piv]=M[piv],M[c]
        M[c]=[x/M[c][c] for x in M[c]]
        for r in range(n):
            if r!=c: M[r]=[a-M[r][c]*b for a,b in zip(M[r],M[c])]
    return [M[i][n] for i in range(n)]
A=[[1,1,0,0],[1,0,1,0],[1,0,0,1],[0,1,0,1],[0,0,1,1]]
v=solve(A,[Fr(2*f) for f in F]); print("  labels (a,b,c,d) =",[str(x) for x in v],"; residu =",[2*F[r]-sum(A[r][i]*v[i] for i in range(4)) for r in range(5)])
# zelfde stelsel in log-basis: 2(log a + log b) = log n -> gebruik exacte 4e-machtswortels: labels^4 via producten
w=solve(A,[Fr(math.log(n)) for n in N]); print("  exp(labels uit log n) =",[round(math.exp(float(x)/2),6) for x in w])
print("  => invoer en uitvoer zijn hetzelfde lineaire stelsel in twee 'bases' (log resp. identiteit); de graaf is K4 min één kant")

print("\n== 6. Omgekeerde puzzel: hoeveel n horen bij een uitvoer f? = aantal Goldbach-splitsingen van 2f ==")
def is_prime(x): return x>2 and all(x%d for d in range(2,int(x**.5)+1))
for f in F+[6,7,11,12,15,20,30]:
    parts=[(p,2*f-p) for p in range(3,f+1) if is_prime(p) and is_prime(2*f-p)]
    print(f"  f={f:>2}: 2f={2*f} = {' = '.join(f'{p}+{q}' for p,q in parts)}  ->  n ∈ {[(p*q)**2 for p,q in parts]}")

print("\n== 7. Hoe atypisch zijn de puzzelgetallen? f − n^¼ voor alle (pq)² met pq < 100 ==")
primes=[p for p in range(3,100) if is_prime(p)]
rows=[]
for p,q in itertools.combinations(primes,2):
    if p*q<100: rows.append((p*q,(p+q)//2,(p+q)/2-(p*q)**0.5))
rows.sort(key=lambda r:r[2])
print("  kleinste overschot:",[(m,f,round(d,2)) for m,f,d in rows[:8]])
print("  grootste overschot:",[(m,f,round(d,2)) for m,f,d in rows[-5:]])
print("  mediaan overschot: %.2f ; puzzel: %s"%(rows[len(rows)//2][2], [round(f-n**0.25,2) for n,f in PAREN]))

print("\n== 8. AM–HM-iteratie: (p,q) -> (f, √n/f) -> ... convergeert naar n^¼; de puzzel is één stap vóór het einde ==")
for n,f in PAREN:
    m=math.isqrt(n); x,y=f, m/f; traj=[(x,round(y,4))]
    for _ in range(3): x,y=(x+y)/2, 2*x*y/(x+y); traj.append((round(x,4),round(y,4)))
    print(f"  n={n}: {traj} -> n^¼={n**0.25:.4f}")
