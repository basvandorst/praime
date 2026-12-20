import subprocess,itertools,os
from lib import clmul
BITS={}
def bits(n):
    if n not in BITS:
        subprocess.run(['./chow',str(n),'bits',f'lm_{n}.bin'],check=True,capture_output=True)
        BITS[n]=open(f'lm_{n}.bin','rb').read(); os.remove(f'lm_{n}.bin')
    return BITS[n]
def compose(F,L):
    r=0;p=1
    while F:
        if F&1: r^=p
        p=clmul(p,L);F>>=1
    return r
def feats(F,k):
    g=lambda j:(F>>j)&1 if 0<=j<=k else 0
    return [k%2,g(k-1),g(k-2),g(k-3),g(0),g(1),g(2),1]
FN=['k','F[k-1]','F[k-2]','F[k-3]','F0','F1','F2','1']
def solve(rows):
    # rows: (featvec, bit); find affine combo over F2 consistent with all
    m=len(rows[0][0]); piv=[]
    A=[ (sum(b<<i for i,b in enumerate(f)), y) for f,y in rows]
    basis={}
    for v,y in A:
        for p in sorted(basis,reverse=True):
            if v>>p&1: bv,by=basis[p]; v^=bv; y^=by
        if v: basis[v.bit_length()-1]=(v,y)
        elif y: return None
    # back-substitute
    sol=0
    for p in sorted(basis):
        bv,by=basis[p]
        val=by
        for q in range(p):
            if bv>>q&1 and sol>>q&1: val^=1
        if val: sol|=1<<p
    return sol
res=[]
for d in (2,3,4):
    for low in range(1<<d):
        L=(1<<d)|low
        if L&1: continue
        rows=[];rows_sq=[]
        for k in range(1,22//d+1):
            n=k*d; b=bits(n)
            for Fl in range(1<<k):
                F=(1<<k)|Fl; f=compose(F,L)
                c=b[f^(1<<n)]
                lam=(c>>2)&1
                rows.append((feats(F,k),lam))
        s=solve(rows)
        desc=None if s is None else ' + '.join(FN[i] for i in range(8) if s>>i&1) or '0'
        res.append((bin(L)[2:],len(rows),desc))
        print('L=',bin(L)[2:],'rows',len(rows),'lambda(F(L)) parity =',desc,flush=True)
