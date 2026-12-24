import math, numpy as np, sys
f=sys.argv[1]; z=np.load(f); S=z['S'].astype(np.float64); P=z['P'].astype(np.float64); SG=z['SG']; Q=z['Q']; xc=float(z['xc']); N=int(z['N']); NG=int(z['NG'])
NMAX=len(S)-1; edges=np.exp(np.linspace(math.log(0.02),math.log(9),25))
osf=np.ones(NMAX+1,dtype=bool); osf[0]=False; osf[0::2]=False
for d in range(2,int(math.isqrt(NMAX))+1): osf[d*d::d*d]=False
Pg=np.zeros((16,NG+1),dtype=np.int16)
for g in range(16):
    Qg=Q[np.arange(len(Q))%16==g]; Pg[g,:]=len(Qg)
    for p in Qg: Pg[g,int(p)::int(p)]-=1
T=S*S-P
def binmask(i):
    lo=int(edges[i]*xc); hi=min(int(edges[i+1]*xc),NMAX); m=np.zeros(NMAX+1,dtype=bool); m[lo:hi+1]=osf[lo:hi+1]&(P[lo:hi+1]>0); return m
feats={'peak':[15],'dip':[16,17],'far':[23]}
print('file %s N=%d xc=%.1f (N-1)/xc=%.5f'%(f,N,xc,(N-1)/xc))
rng=np.random.default_rng(3); B=300; mult=rng.multinomial(16,[1/16]*16,size=B).astype(np.float64)
for name,bins in feats.items():
    m=np.zeros(NMAX+1,dtype=bool)
    for i in bins: m|=binmask(i)
    v=T[m]/P[m]; V=v.mean(); sek=v.std()/math.sqrt(len(v))
    idx=np.nonzero(m)[0]; idx=idx[idx<=NG]
    seb=float('nan'); quarters=[]
    if len(idx)>0 and len(idx)>0.9*m.sum():
        sg=SG[:,idx].astype(np.float64); pg=Pg[:,idx].astype(np.float64)
        out=[]
        for b in range(B):
            mm=mult[b]; Sb=mm@sg; Pb=(mm*mm)@pg; ok=Pb>0; out.append(np.mean((Sb[ok]**2-Pb[ok])/Pb[ok]))
        seb=np.std(out)
        for q in range(4):
            sel=np.array([g%4==q for g in range(16)],dtype=np.float64); Sq=sel@sg; Pq=sel@pg; ok=Pq>0
            quarters.append(np.mean((Sq[ok]**2-Pq[ok])/Pq[ok]))
    qs='' if not quarters else ' quarters: %s mean=%+.4f se=%.4f'%(' '.join('%+.4f'%x for x in quarters),np.mean(quarters),np.std(quarters,ddof=1)/2)
    print('%-4s V=%+.4f se_k=%.4f se_boot=%.4f n=%d%s'%(name,V,sek,seb,len(v),qs))
print('full profile:')
for i in range(24):
    m=binmask(i); v=T[m]/P[m]; print('[%6.3f,%6.3f) %+.4f +- %.4f n=%d'%(edges[i],edges[i+1],v.mean(),v.std()/math.sqrt(len(v)),len(v)))
