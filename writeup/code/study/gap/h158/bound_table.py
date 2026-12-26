# Theorem Q bound  E >= sum_x w(x) / (16 sqrt(W_q) + 2),  W_q = q(q+1)/2 + 1,  w(x) = min(1, sqrt(Y) x^(-3/2)),
# band z = Y^(1/3) .. A = floor(sqrt Y); compared with h155 Theorem 1 (16 sqrt(L) + 2L, L = lcm(1..q)) and the hull edge counts of h105.
import math, json
from math import gcd
def lcm_upto(q):
    L=1
    for i in range(1,q+1): L=L*i//gcd(L,i)
    return L
def sumw(Y):
    z=int(round(Y**(1/3))); A=int(math.isqrt(Y))
    # sum_{z<x<=A} sqrt(Y) x^(-3/2): integral approximation with endpoint correction is enough here; do exact sum for 1e8, chunked for larger
    import numpy as np
    s=0.0; x=z+1
    while x<=A:
        xe=min(A,x+10_000_000); xs=np.arange(x,xe+1,dtype=np.float64); s+=float(np.sum(np.sqrt(Y)*xs**-1.5)); x=xe+1
    return s
hull={10**8:998,10**10:6068,10**12:33013}
out={}
for Y in (10**8,10**10,10**12):
    S=sumw(Y); row={'sum_w':S,'hull_edges':hull[Y]}
    for q in range(1,11):
        W=q*(q+1)//2+1; L=lcm_upto(q)
        cQ=16*math.sqrt(W)+2; c155=16*math.sqrt(L)+2*L
        row[f'q={q}']={'W_q':W,'L':L,'bound_Q':S/cQ,'bound_h155':S/c155,'Y_min_for_lemma2 (4096 W^2)':4096*W*W}
        print(f'Y={Y:.0e} q={q:2d} W={W:3d} L={L:6d}  E>= {S/cQ:9.1f} (Theorem Q)   {S/c155:9.1f} (h155)   hull {hull[Y]}')
    out[str(Y)]=row
json.dump(out,open('bound_table.json','w'),indent=1)
