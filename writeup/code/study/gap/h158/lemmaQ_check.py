# Lemma Q check: a sum of periodic functions with periods d_1..d_k (integer or mod-2 coefficients)
# cannot equal 1 on [1,W] and 0 on [W+1,2W] once W >= sum d_i + 1.
# For each period set we find the minimal W for which the step pattern is NOT representable,
# over Q (rank test) and over GF(2) (Gaussian elimination), and compare with sum(d)+1.
import itertools, json, sys
from fractions import Fraction

def rank_Q(rows):
    rows=[[Fraction(v) for v in r] for r in rows]; rk=0; ncol=len(rows[0]) if rows else 0
    for c in range(ncol):
        piv=None
        for i in range(rk,len(rows)):
            if rows[i][c]!=0: piv=i;break
        if piv is None: continue
        rows[rk],rows[piv]=rows[piv],rows[rk]
        pv=rows[rk][c]; rows[rk]=[v/pv for v in rows[rk]]
        for i in range(len(rows)):
            if i!=rk and rows[i][c]!=0:
                f=rows[i][c]; rows[i]=[a-f*b for a,b in zip(rows[i],rows[rk])]
        rk+=1
    return rk

def rank_F2(rows):
    rows=[int(''.join('1' if v%2 else '0' for v in r),2) for r in rows]; rk=0; basis=[]
    for r in rows:
        for b in basis: r=min(r,r^b)
        if r: basis.append(r); rk+=1
    return rk

def representable(periods, W, field):
    # unknowns: for each period d, d values f_d(0..d-1). Equations: y=1..2W: sum_d f_d(y mod d) = target(y)
    cols=[(d,j) for d in periods for j in range(d)]
    A=[]; b=[]
    for y in range(1,2*W+1):
        A.append([1 if (y % d)==j else 0 for (d,j) in cols]); b.append(1 if y<=W else 0)
    rk=rank_Q if field=='Q' else rank_F2
    r1=rk([row[:] for row in A]); r2=rk([row+[bb] for row,bb in zip(A,b)])
    return r1==r2

out={}
sets=[(1,),(2,),(3,),(2,3),(2,4),(3,4),(2,3,4),(2,3,5),(3,5),(4,6),(2,3,4,5),(5,7),(2,3,4,5,6),(3,4,5,6,7)]
for ps in sets:
    S=sum(ps)
    res={}
    for field in ('Q','F2'):
        Wmin=None
        for W in range(1,S+3):
            if not representable(ps,W,field): Wmin=W;break
        res[field]=Wmin
    out[str(ps)]={'sum_d':S,'bound_W':S+1,'minimal_impossible_W_Q':res['Q'],'minimal_impossible_W_F2':res['F2'],
                  'lemma_holds':all(res[f] is not None and res[f]<=S+1 for f in res)}
    print(ps, out[str(ps)])
json.dump(out,open('lemmaQ_check.json','w'),indent=1)
print('ALL HOLD:',all(v['lemma_holds'] for v in out.values()))
