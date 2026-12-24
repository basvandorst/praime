# X_oo, X_ee, X_oe in kernel units (z_psi normalisation) with 16-group prime bootstrap; identity check vs class columns.
import sys, math, json, numpy as np
f=sys.argv[1]; lams=[float(x) for x in sys.argv[2].split(',')]; tag=sys.argv[3]
d=np.load(f); xc=float(d['xc']); NMAX=int(d['NMAX']); N=int(d['N']); Ng=d['Ng'].astype(float); cls=d['cls']
S=d['S'][(np.arange(0))]
S=d['S']; E=d['E']; P=d['P']
idx=np.arange(NMAX+1); sq=np.ones(NMAX+1,dtype=bool); sq[0]=False
for dd in range(2,int(math.isqrt(NMAX))+1): sq[dd*dd::dd*dd]=False
oi=np.nonzero(sq&(idx%2==1))[0]; oo=(oi-1)//2
S=S[oo].astype(np.float64); E=E[oo].astype(np.float64); P=P[oo].astype(np.float64); SG=np.ascontiguousarray(d['SG'][:,oo]); EG=np.ascontiguousarray(d['EG'][:,oo])
# class counts per group for the diagonal of S*E: sum_p (2/p) restricted to primes coprime to k ~ (N1-N5) (exact: D_k = sum_{p not| k} (2/p))
Q=d['Q']; two=np.where(cls==1,1,-1).astype(np.int64); Dk=np.full(NMAX+1,two.sum(),dtype=np.int64)
for p,s in zip(Q,two): Dk[int(p)::int(p)]-=s
Dk=Dk[oi].astype(np.float64)
gcls=np.array([two[g::16].sum() for g in range(16)],dtype=float)  # sum (2/p) per group
DG=np.zeros((16,NMAX+1),dtype=np.int16)
for g in range(16): DG[g,:]=gcls[g]
for i,(p,s_) in enumerate(zip(Q,two)): DG[i%16,int(p)::int(p)]-=s_
DG=np.ascontiguousarray(DG[:,oi])   # int16; exact per-group diagonal of S*E: sum_{p in g, p not | k} (2/p)
n=oi.astype(np.float64); Phi=lambda x: x**4*np.exp(-x*x/2)
rng=np.random.default_rng(7); B=150; mult=rng.multinomial(16,[1/16]*16,size=B).astype(np.float64)
def gsum(G,m):
    acc=np.zeros(len(oi)); 
    for g in range(16):
        if m[g]: acc+=m[g]*G[g]
    return acc
res={}
print('%5s | %8s %6s | %8s %6s | %8s %6s | identity check (from class columns)'%('lam','X_oo','se','X_ee','se','X_oe','se'))
for lam in lams:
    M=lam*xc
    if 6.5*M>NMAX: print('lam %.2f skipped (NMAX)'%lam); continue
    w=Phi(n/M); Den=w.sum(); norm=N*(N-1)/xc
    def X(Sa,Ea,Pa,Da,Na):
        nn=Na*(Na-1)/xc
        return ((w*(Sa*Sa-Pa)).sum()/Den/nn, (w*(Ea*Ea-Pa)).sum()/Den/nn, (w*(Sa*Ea-Da)).sum()/Den/nn)
    v=X(S,E,P,Dk,N)
    bs=[]
    for b in range(B):
        m=mult[b]; Sa=gsum(SG,m); Ea=gsum(EG,m); Na=m@Ng; Pa=((m*m)@Ng)/N*P; Da=gsum(DG,m*m)
        bs.append(X(Sa,Ea,Pa,Da,Na))
    se=np.std(np.array(bs),axis=0)
    # identity check: class columns S1=(S+E)/2, S5=(S-E)/2 -> Psi11, Psi55, Psi15 (z_psi normalisation) -> back to X
    S1=(S+E)/2; S5=(S-E)/2; N1=int((cls==1).sum()); N5=int((cls==5).sum())
    P1=np.full(NMAX+1,N1,dtype=np.int64); P5=np.full(NMAX+1,N5,dtype=np.int64)
    for p,c in zip(Q,cls):
        (P1 if c==1 else P5)[int(p)::int(p)]-=1
    P1=P1[oi].astype(float); P5=P5[oi].astype(float)
    Psi11=(w*(S1*S1-P1)).sum()/Den/(N1*(N1-1)/xc); Psi55=(w*(S5*S5-P5)).sum()/Den/(N5*(N5-1)/xc); Psi15=(w*(S1*S5)).sum()/Den/(N1*N5/xc)
    chk=((Psi11+Psi55+2*Psi15)/4,(Psi11+Psi55-2*Psi15)/4,(Psi11-Psi55)/4)
    res['%.4f'%lam]=dict(X=list(map(float,v)),se=list(map(float,se)),Psi=[float(Psi11),float(Psi55),float(Psi15)],X_from_Psi=list(map(float,chk)))
    print('%5.2f | %8.3f %6.3f | %8.3f %6.3f | %8.3f %6.3f | Psi11 %.3f Psi55 %.3f Psi15 %.3f -> %.3f %.3f %.3f'%(lam,v[0],se[0],v[1],se[1],v[2],se[2],Psi11,Psi55,Psi15,*chk))
json.dump(dict(xc=xc,N=N,res=res),open('X_%s.json'%tag,'w'),indent=1)
