#!/usr/bin/env python3
"""Expected 'n of n' hits for the FULL integer-valued lattice (binomial basis), per degree,
with exact small-prime admissibility, plus candidates-per-night cost estimate."""
import sys, math, subprocess
sys.path.insert(0,'/tmp/prime')
from model import model, D, primes_upto
from gain import falling, vfact
from math import comb
def basis_mod_p(p,d,n):
    pts=list(range(min(n,p**20)))  # window
    rows=[[comb(x,j)%p for x in range(n)] for j in range(d+1)]
    # gaussian elimination to get independent rows
    basis=[]
    for g in rows:
        g=list(g)
        for b in basis:
            piv=next(i for i,v in enumerate(b) if v)
            if g[piv]:
                f=g[piv]*pow(b[piv],-1,p)%p
                g=[(gi-f*bi)%p for gi,bi in zip(g,b)]
        if any(g): basis.append(g)
    return basis
def adm_full(p,d,n):
    """fraction of b mod p (in Z_p^{d+1}) with sum b_j C(x,j) != 0 mod p for all x in window"""
    basis=basis_mod_p(p,d,n); k=len(basis)
    inp=f"{p} {n} {k}\n"+"\n".join(" ".join(map(str,r)) for r in basis)+"\n"
    out=subprocess.run(['/tmp/prime/zf'],input=inp,capture_output=True,text=True).stdout.split()
    cnt,tot=int(out[0]),int(out[1])
    # vectors in Z_p^{d+1} map onto span with kernel size p^(d+1-k); fraction unchanged
    return cnt/tot
def index_full(d):
    return math.prod(math.factorial(j) for j in range(d+1))
if __name__=="__main__":
    n=int(sys.argv[1]) if len(sys.argv)>1 else 59
    print(f"n={n}. Full integer-valued lattice.  adm = prod_p adm_p over p<=61 (exact for p<=7, D_d(p) beyond)")
    print(f"{'d':>2} {'adm_full':>9} {'gain_vs_int':>11} | {'B':>7} {'N_full':>9} {'N_adm':>9} {'size=p/adm':>10} {'E_full':>9}")
    for d in [5,6,7,8,9]:
        adm=1.0; gain=1.0
        for p in primes_upto(61):
            if p<=d:
                a=adm_full(p,d,n); adm*=a
                idx=p**sum(vfact(j,p) for j in range(d+1))
                gain*=idx*a/D(d,p)
            else:
                adm*=D(d,p)
        for B in [3e5,1e6,3e6,1e7,3e7,1e8]:
            mm=model(d,n,B,samples=4000)
            Nfull=mm['N']; Nadm=Nfull*adm; E=Nadm*mm['size']
            print(f"{d:2d} {adm:9.2e} {gain:11.3g} | {B:7.0e} {Nfull:9.2e} {Nadm:9.2e} {mm['size']:10.2e} {E:9.2e}",flush=True)
