import math, itertools
from fractions import Fraction as Fr
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10),(13225,14),(43681,15)]
def pq(m):
    p=next(d for d in range(2,m) if m%d==0); return p,m//p
rows=[]
for n,f in PAREN:
    m=math.isqrt(n); p,q=pq(m); b=(q-p)//2
    add=sum(i+j for i in range(1,p+1) for j in range(1,q+1))
    mul=sum(i*j for i in range(1,p+1) for j in range(1,q+1))
    rect=math.comb(p+1,2)*math.comb(q+1,2)
    absd=sum(abs(i-j) for i in range(1,p+1) for j in range(1,q+1))
    mn=sum(min(i,j) for i in range(1,p+1) for j in range(1,q+1))
    grid_edges=p*(q-1)+q*(p-1)
    # K_{p,q}: gesloten wandelingen tr A^2, tr A^4 ; Laplace-eigenwaarden
    trA2=2*p*q; trA4=2*(p*q)**2
    lap=sorted([0]+[p]*(q-1)+[q]*(p-1)+[p+q])
    # parabool y = x² − 2fx + √n: top (f, −b²), y-as √n; Newton vanaf 0
    newton0=Fr(m,2*f)
    drum=Fr(1,p*p)+Fr(1,q*q); plaat=Fr((p*p+q*q)*p*q,12)
    rows.append((n,f,m,p,q,b,add,mul,rect,absd,mn,grid_edges,trA2,trA4,lap[-1],newton0,drum,plaat))
    print(f"n={n:>6}: Σ(i+j)={add}=√n(f+1)={m*(f+1)} | Σij={mul}=#rechthoeken={rect}=√n·σ/4={m*(m+2*f+1)//4} | Σ|i−j|={absd} | Σmin={mn} | roosterkanten={grid_edges}=2√n−2f={2*m-2*f} | K_pq: trA²={trA2}=2√n, trA⁴={trA4}=2n, λ_max(Laplace)={lap[-1]}=2f | Newton vanaf 0: {newton0}=√n/(2f) | trommel 1/p²+1/q²={drum}=(4f²−2√n)/n={Fr(4*f*f-2*m,n)} | plaat I={plaat}=√n(2f²−√n)/6={Fr(m*(2*f*f-m),6)}")
# fit Σ|i−j| en Σmin als polynoom in f en m: probeer basis {1, f, m, f², fm, f³, ...} met kleine rationale coëfficiënten via exact oplossen op 7 punten
import itertools
basis=[("1",lambda f,m:1),("f",lambda f,m:f),("m",lambda f,m:m),("f²",lambda f,m:f*f),("fm",lambda f,m:f*m),("f³",lambda f,m:f**3),("m²",lambda f,m:m*m),("f²m",lambda f,m:f*f*m)]
def solve(A,y):
    k=len(A[0]); M=[[sum(Fr(A[r][i])*A[r][j] for r in range(len(A))) for j in range(k)]+[sum(Fr(A[r][i])*y[r] for r in range(len(A)))] for i in range(k)]
    for c in range(k):
        piv=next((r for r in range(c,k) if M[r][c]!=0),None)
        if piv is None: return None
        M[c],M[piv]=M[piv],M[c]; M[c]=[x/M[c][c] for x in M[c]]
        for r in range(k):
            if r!=c: M[r]=[a-M[r][c]*b for a,b in zip(M[r],M[c])]
    return [M[i][k] for i in range(k)]
for name,idx in (("Σ|i−j|",9),("Σmin(i,j)",10)):
    y=[Fr(r[idx]) for r in rows]
    for size in (3,4,5):
        found=False
        for combo in itertools.combinations(basis,size):
            A=[[fn(r[1],r[2]) for _,fn in combo] for r in rows]
            c=solve(A,y)
            if c and all(sum(c[i]*A[r][i] for i in range(size))==y[r] for r in range(7)):
                print(f"  {name} = "+" + ".join(f"({ci})·{nm}" for ci,(nm,_) in zip(c,combo) if ci)); found=True; break
        if found: break
