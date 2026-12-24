# Reference profiles on the 9jj 24-bin grid (0.02..9), odd squarefree k, V = mean (S^2-P)/P per bin.
import math, numpy as np, sys
edges=np.exp(np.linspace(math.log(0.02),math.log(9),25))
def profile(S,P,xc,SG=None,NG=None,label=''):
    S=S.astype(np.float64); P=P.astype(np.float64); NMAX=len(S)-1
    osf=np.ones(NMAX+1,dtype=bool); osf[0]=False; osf[0::2]=False
    for d in range(2,int(math.isqrt(NMAX))+1): osf[d*d::d*d]=False
    T=S*S-P
    print(label)
    rows=[]
    for i in range(24):
        lo=int(edges[i]*xc); hi=min(int(edges[i+1]*xc),NMAX)
        if lo>=NMAX: rows.append((edges[i],edges[i+1],np.nan,np.nan,0)); continue
        m=np.zeros(NMAX+1,dtype=bool); m[lo:hi+1]=osf[lo:hi+1]&(P[lo:hi+1]>0)
        v=T[m]/P[m]; V=v.mean(); se=v.std()/math.sqrt(len(v))
        seb=np.nan
        if SG is not None and hi<=NG:
            idx=np.nonzero(m)[0]; rng=np.random.default_rng(1); B=300
            sg=SG[:,idx].astype(np.float64); 
            # per-group coprime counts
            out=[]
            for b in range(B):
                mm=rng.multinomial(16,[1/16]*16).astype(np.float64)
                Sb=mm@sg; Pb=(mm*mm)@Pg[:,idx]
                out.append(np.mean((Sb*Sb-Pb)/Pb))
            seb=np.std(out)
        rows.append((edges[i],edges[i+1],V,se,len(v),seb))
        print('[%6.3f,%6.3f) V=%+.4f se_k=%.4f se_boot=%s n=%d'%(edges[i],edges[i+1],V,se,('%.4f'%seb if seb==seb else 'na'),len(v)))
    return rows
for f,lab in [('/tmp/claude-1000/s/687288074341/scratchpad/z_halfV/cell8.npz','cell8 1mod8 [200000,280000)'),('/tmp/claude-1000/s/687288074341/scratchpad/z_fixedpoint/S8.npz','S8 1mod8 [16000,32000)')]:
    z=np.load(f); print(f, z.files)
    Q=z['Q'] if 'Q' in z.files else None
    xc=float(z['xc']) if 'xc' in z.files else math.sqrt(16000*32000)
    LIM=int(9.2*xc)+1
    S=z['S'][:LIM]; P=z['P'][:LIM] if 'P' in z.files else None
    if P is None:
        # rebuild P from Q
        NMAX=len(S)-1; P=np.full(NMAX+1,len(Q),dtype=np.int32)
        for p in Q: P[int(p)::int(p)]-=1
    SG=z['SG'][:,:LIM] if 'SG' in z.files else None; NG=min(int(z['NG']),LIM-1) if 'NG' in z.files else None
    if SG is not None:
        Pg=np.zeros((16,NG+1)); 
        for g in range(16):
            Qg=Q[np.arange(len(Q))%16==g]; Pg[g,:]=len(Qg)
            for p in Qg: Pg[g,int(p)::int(p)]-=1
    N=len(Q); print('N=%d xc=%.1f (N-1)/xc=%.5f'%(N,xc,(N-1)/xc))
    profile(S,P,xc,SG,NG,lab)
