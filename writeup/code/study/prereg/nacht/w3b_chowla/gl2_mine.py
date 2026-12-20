import random,itertools
from berl import *
exec(open('l3_test.py').read().split('seed=int')[0].split('def lam(f)')[1].join(['def lam(f)','']) if False else '')
from l3_helpers import lam_any
def feats(F,k):
    g=lambda j:(F>>j)&1 if 0<=j<=k else 0
    return [k&1,(k>>1)&1,g(k-1),g(k-2),g(0),g(1),g(2),g(3),g(1)&g(2),g(1)&g(3),g(2)&g(3),1]
FN=['k0','k1','Fk-1','Fk-2','F0','F1','F2','F3','F1F2','F1F3','F2F3','1']
def solve(rows):
    basis={}
    for f,y in rows:
        v=sum(b<<i for i,b in enumerate(f))
        for p in sorted(basis,reverse=True):
            if v>>p&1: bv,by=basis[p]; v^=bv; y^=by
        if v: basis[v.bit_length()-1]=(v,y)
        elif y: return None
    sol=0
    for p in sorted(basis):
        bv,by=basis[p]; val=by
        for q in range(p):
            if bv>>q&1 and sol>>q&1: val^=1
        if val: sol|=1<<p
    return sol
random.seed(31)
for L in (0b1000,0b1100,0b1010,0b1110,0b100000,0b110000,0b101000,0b1001,0b1011,0b100100):
    rows=[]
    for _ in range(500):
        k=random.randint(2,30); F=(1<<k)|random.getrandbits(k)
        f=compose(F,L); l=lam_any(f)
        rows.append((feats(F,k),1 if l==-1 else 0))
    s=solve(rows)
    d=None if s is None else (' + '.join(FN[i] for i in range(len(FN)) if s>>i&1) or '0')
    print('L=',bin(L)[2:],"L'=",bin(deriv(L))[2:],'lambda(F(L)) parity =',d,flush=True)
