import sys, math, numpy as np; from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); out=sys.argv[3]
rng=np.random.default_rng(7)
Q=np.array([p for p in primerange(x1,x2)]); N=len(Q); xc=math.sqrt(x1*x2)
cls=(Q%4).astype(np.int64); c1=(cls==1); c3=(cls==3)
tabs={}
for p in Q:
    t=-np.ones(int(p),dtype=np.int8); t[0]=0; t[(np.arange(1,p)**2)%p]=1; tabs[int(p)]=t
KMAX=int(9*xc)+1; SEG=100_000
rb=np.exp(np.linspace(math.log(0.02),math.log(9),25)); nb=24
B=200; Wb=rng.multinomial(N,np.ones(N)/N,size=B).astype(np.float32)
# accumulators: T1,T3,P1,P3,TA,TB,P, AB ; bootstrap versions
names=['T1','T3','P1','P3','TA','TB','P','AB']
acc={n:np.zeros(nb) for n in names}; accb={n:np.zeros((B,nb)) for n in names}
cnt=np.zeros(nb)
# per k mod 4 split for exploratory: TA,TB,P by kclass
accq={n:np.zeros((2,nb)) for n in ['TA','TB','P']}
for lo in range(1,KMAX+1,SEG):
    hi=min(lo+SEG,KMAX+1); k=np.arange(lo,hi); sq=np.ones(hi-lo,dtype=bool)
    for d in range(2,int(math.isqrt(hi))+1): sq[(-lo)%(d*d)::d*d]=False
    k=k[sq&(k%2==1)]; nk=len(k)
    X=np.empty((N,nk),dtype=np.int8)
    for i,p in enumerate(Q): X[i]=tabs[int(p)][k%p]      # Legendre (k/p)
    chi4k=np.where(k%4==1,1,-1).astype(np.int8)
    nz=(X!=0)
    S1=X[c1].sum(0,dtype=np.int64); S3=X[c3].sum(0,dtype=np.int64)
    P1=nz[c1].sum(0); P3=nz[c3].sum(0); P=P1+P3
    # psi_k(p)=(p/k): = (k/p) for p=1, chi4(k)(k/p) for p=3
    A=S1+chi4k*S3; Bk=S1-chi4k*S3
    T1=(S1*S1-P1).astype(float); T3=(S3*S3-P3).astype(float); TA=(A*A-P).astype(float); TB=(Bk*Bk-P).astype(float); AB=(A*Bk).astype(float)
    Xf=X.astype(np.float32); nzf=nz.astype(np.float32)
    W1=Wb*c1[None,:]; W3=Wb*c3[None,:]
    bS1=W1@Xf; bS3=W3@Xf; bP1=(W1**2)@nzf; bP3=(W3**2)@nzf; bP=bP1+bP3
    bA=bS1+chi4k*bS3; bB=bS1-chi4k*bS3
    bT1=bS1**2-bP1; bT3=bS3**2-bP3; bTA=bA**2-bP; bTB=bB**2-bP; bAB=bA*bB
    r=k/xc; ib=np.searchsorted(rb,r,side='right')-1; ok=(ib>=0)&(ib<nb)
    vals={'T1':T1,'T3':T3,'P1':P1.astype(float),'P3':P3.astype(float),'TA':TA,'TB':TB,'P':P.astype(float),'AB':AB}
    bvals={'T1':bT1,'T3':bT3,'P1':bP1,'P3':bP3,'TA':bTA,'TB':bTB,'P':bP,'AB':bAB}
    np.add.at(cnt,ib[ok],1)
    for n in names: np.add.at(acc[n],ib[ok],vals[n][ok])
    for b in range(nb):
        m=ok&(ib==b)
        if m.any():
            for n in names: accb[n][:,b]+=bvals[n][:,m].sum(1)
            for q,kc in ((0,1),(1,3)):
                mm=m&(k%4==kc)
                for n in ['TA','TB','P']: accq[n][q,b]+=vals[n][mm].sum()
np.savez(out,rb=rb,cnt=cnt,N=N,xc=xc,Q=Q,**{'a_'+n:acc[n] for n in names},**{'b_'+n:accb[n] for n in names},**{'q_'+n:accq[n] for n in ['TA','TB','P']})
print('cell [%d,%d) N=%d (1mod4 %d, 3mod4 %d) xc=%.1f'%(x1,x2,N,c1.sum(),c3.sum(),xc))
