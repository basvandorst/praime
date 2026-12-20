#!/usr/bin/env python3
"""(index fixed: [L_m:Z[x]_d] = prod_j p^min(a,v_p(j!)))
Exact arithmetic gain of using P=Q/m (Q integer coeffs, m = p^a) vs integer coefficients,
per prime power, for window length n: gain = [L_m : Z[x]_d] * adm_L / adm_Z.
Uses Kempner's basis: {Q : Q(Z) in p^a Z} = span_Z p^{max(a-v_p(j!),0)} (x)_j."""
import itertools, sys
def vp(k,p):
    v=0
    while k%p==0 and k>0: k//=p; v+=1
    return v
def vfact(j,p): return sum(vp(i,p) for i in range(1,j+1))
def falling(x,j):
    r=1
    for i in range(j): r*=(x-i)
    return r
def zero_free_fraction(gens,p,pts):
    # gens: list of vectors over F_p (functions on pts); enumerate span
    # reduce to basis via gaussian elimination
    basis=[]
    for g in gens:
        g=list(g)
        for b in basis:
            piv=next(i for i,v in enumerate(b) if v)
            if g[piv]:
                f=g[piv]*pow(b[piv],-1,p)%p
                g=[(gi-f*bi)%p for gi,bi in zip(g,b)]
        if any(g): basis.append(g)
    k=len(basis); N=len(pts); cnt=0
    for coefs in itertools.product(range(p),repeat=k):
        v=[0]*N
        for c,b in zip(coefs,basis):
            if c:
                for i in range(N): v[i]=(v[i]+c*b[i])%p
        if all(v): cnt+=1
    return cnt/p**k
def gain(p,a,d,n):
    pm=p**(a+1); pts=list(range(min(n,pm)))
    index=1; gens=[]
    for j in range(d+1):
        index*=p**min(a,vfact(j,p))
        if vfact(j,p)<=a:
            gens.append([ (falling(x,j)//p**vfact(j,p))%p for x in pts])
    admL=zero_free_fraction(gens,p,pts)
    pts0=list(range(min(n,p)))
    gens0=[[falling(x,j)%p for x in pts0] for j in range(d+1)]
    admZ=zero_free_fraction(gens0,p,pts0)
    return index,admL,admZ,index*admL/admZ
if __name__=="__main__":
    n=int(sys.argv[1]) if len(sys.argv)>1 else 59
    print(f"n={n}: gain factor (expected hits per unit volume) of denominator p^a vs integer coeffs")
    print("p a | d=2      3        4        5        6        7        8        9       10")
    for p in [2,3,5,7]:
        for a in range(1,6 if p==2 else 4 if p==3 else 3):
            row=[]
            for d in range(2,11):
                try:
                    idx,aL,aZ,g=gain(p,a,d,n); row.append(f"{g:8.3g}")
                except Exception as e: row.append("   err  ")
            print(f"{p} {a} | "+" ".join(row))
