import sys, math, itertools
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
from hl import deg, pmod, pmul, npi, irreducibles, C
JMAX=17
IRR=irreducibles(8)
T=0b110
_g=None
def gtab():
    global _g
    if _g is None:
        g={}
        smallQ=[Q for Q in IRR if deg(Q)>=2]
        for l in range(1,1<<(JMAX-1)):
            k=pmul(T,l); x=k
            while pmod(x,2)==0: x=pdiv(x,2)
            while pmod(x,3)==0: x=pdiv(x,3)
            v=1.0
            for Q in smallQ:
                if deg(Q)>deg(x): break
                if pmod(x,Q)==0:
                    v*=rQ(Q)
                    while pmod(x,Q)==0: x=pdiv(x,Q)
            if x!=1: v*=rQ(x)
            g[k]=v
        _g=g
    return _g
def pdiv(a,b):
    q=0; db=deg(b)
    while a and deg(a)>=db:
        sh=deg(a)-db; q^=1<<sh; a^=b<<sh
    return q
_cum={}
def cumL(L):
    if L in _cum: return _cum[L]
    g=gtab(); base=pmul(T,L); db=deg(base); acc=[0.0]*(JMAX+1)
    if db<=JMAX:
        for l in range(1,1<<(JMAX-db+1)):
            k=pmul(base,l); acc[deg(k)]+=g[k]
    c=[0.0]*(JMAX+1); s=0.0
    for j in range(JMAX+1): s+=acc[j]; c[j]=s
    _cum[L]=c; return c
def rQ(Q): e=deg(Q); return (2**e-1)/(2**e-2)
def G_e(efac,J):
    if J<2: return 0.0
    if J>JMAX: raise ValueError('J too big')
    tot=0.0
    small=[Q for Q in efac if deg(Q)<=J-2]
    for r in range(len(small)+1):
        for sub in itertools.combinations(small,r):
            L=1; w=1.0
            for Q in sub: L=pmul(L,Q); w*=(1/rQ(Q)-1)
            if deg(L)>J-2: continue
            tot+=w*cumL(L)[J]
    pe=1.0
    for Q in efac: pe*=rQ(Q)
    return pe*tot
def K_comp(facs,mmax):
    D=sum(deg(P) for P in facs); nprim=1
    for P in facs: nprim*=(2**deg(P)-2)
    out=[]
    for m in range(1,mmax+1):
        psi0=2**m-sum(deg(P) for P in facs if m%deg(P)==0)
        S2=sum(e*e*npi(e) for e in range(1,m+1) if m%e==0)-sum(deg(P)**2 for P in facs if m%deg(P)==0)
        tot=0.0
        r=len(facs)
        for mask in range(1<<r):
            ef=[facs[i] for i in range(r) if mask>>i&1]
            de=sum(deg(Q) for Q in ef)
            mu=(-1)**(r-len(ef)); phi=1; E=1
            for Q in ef: phi*=(2**deg(Q)-1); E*=2**deg(Q)
            if not ef:
                W=(psi0+1)**2
            else:
                J=m-1-de
                OD=2**m*4*C*G_e(ef,J) if J>=2 else 0.0
                j=m-de
                A1=2**j*E/phi if j>=2 else 0.0
                W=S2+1+OD+2*A1
            tot+=mu*phi*W
        out.append(tot/(nprim*2**m))
    return out
def composites(D):
    pr=[p for p in irreducibles(D) if deg(p)>=2]
    res=[]
    def rec(start,cur,dsum):
        if len(cur)>=2 and dsum==D: res.append(list(cur))
        for i in range(start,len(pr)):
            dp=deg(pr[i])
            if dsum+dp>D: continue
            cur.append(pr[i]); rec(i+1,cur,dsum+dp); cur.pop()
    rec(0,[],0)
    return res
def mean_Kc(D,mmax):
    ms=composites(D); acc=[0.0]*mmax; W=0
    for f in ms:
        n=1
        for P in f: n*=(2**deg(P)-2)
        k=K_comp(f,mmax)
        for i in range(mmax): acc[i]+=n*k[i]
        W+=n
    return [a/W for a in acc], len(ms), W
if __name__=='__main__':
    D=int(sys.argv[1]); mm=int(sys.argv[2])
    k,nm,W=mean_Kc(D,mm)
    print('D',D,'moduli',nm,'prim chars',W)
    print(' '.join('%d:%.4f'%(i+1,x) for i,x in enumerate(k)))
