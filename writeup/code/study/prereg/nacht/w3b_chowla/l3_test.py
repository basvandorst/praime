import random,sys
from berl import *
def lam(f):
    if not squarefree(f): return None
    return -1 if nfactors_sqfree(f)&1 else 1
def lam_any(f):
    # Liouville for possibly nonsquarefree f via squarefree decomposition by repeated gcd with derivative
    from lib import clmul
    tot=0
    def sqrt_poly(g):
        r=0;i=0
        while g>>i:
            if (g>>i)&1: r|=1<<(i//2)
            i+=2
        return r
    def omega_par(g):
        if g==1: return 0
        d=deriv(g)
        if d==0: return 0  # g = h^2 -> even
        c=gcd(g,d)
        if c==1: return nfactors_sqfree(g)&1
        # g = c * (g/c): Omega(g)=Omega(c)+Omega(g/c)
        q=0;a=g;db=c.bit_length()
        while a.bit_length()>=db:
            s=a.bit_length()-db;q|=1<<s;a^=c<<s
        return (omega_par(c)+omega_par(q))&1
    return -1 if omega_par(f) else 1
seed=int(sys.argv[1]); random.seed(seed)
res={}
def rec(name,ok):
    e=res.setdefault(name,[0,0]); e[0]+=1; e[1]+= (0 if ok else 1)
# GL on fresh random L = A^2 + t
for _ in range(40):
    e=random.randint(3,8); A=(1<<e)|random.getrandbits(e)
    Asq=0
    for i in range(e+1):
        if A>>i&1: Asq|=1<<(2*i)
    L=Asq^2
    lL=lam_any(L); lL1=lam_any(L^1)
    for _ in range(60):
        k=random.randint(2,max(2,200//(2*e)))
        F=(1<<k)|random.getrandbits(k); f=compose(F,L)
        fk=(F>>(k-1))&1
        pred=(lL**(k+fk))*(lL1**fk)
        sqF=squarefree(F); sqf=squarefree(f)
        rec('SQ',sqF==sqf)
        if sqf: rec('GL',lam(f)==pred)
# AL additive deg 8,16
Ls=[(1<<8)|(a<<4)|(b<<2)|2 for a in (0,1) for b in (0,1)]+[(1<<16)|(a<<8)|(b<<4)|(c<<2)|2 for a in (0,1) for b in (0,1) for c in (0,1)]
for L in Ls:
    for _ in range(40):
        k=random.randint(3,160//(L.bit_length()-1)+2); F=(1<<k)|random.getrandbits(k); f=compose(F,L)
        if squarefree(f): rec('AL',lam(f)==1)
for L,pr in ((0b10010,'k'),(0b10110,'1')):
    for _ in range(80):
        k=random.randint(5,40); F=(1<<k)|random.getrandbits(k); f=compose(F,L)
        if squarefree(f): rec('AL4',lam(f)==((-1)**k if pr=='k' else 1))
# AS2 palindromes large degree
for _ in range(300):
    k=random.randint(15,70); F=(1<<k)|random.getrandbits(k)
    g=0
    for j in range(k+1):
        if F>>j&1:
            p=1
            for _ in range(j): p=clmul(p,5)
            g^=clmul(1<<(k-j),p)
    j0=(F&-F).bit_length()-1; pred=-1 if (F>>(j0+1))&1 else 1
    if squarefree(g): rec('AS2L',lam(g)==pred)
    else: rec('AS2L',lam_any(g)==pred)
for k,v in res.items(): print(f'{k}: tested {v[0]} violations {v[1]}')
