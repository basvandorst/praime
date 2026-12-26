import numpy as np, json, math, sys, time
Y=10**8; eps=0.25; G=32768
def run(X, npts=None):
    t0=time.time()
    xs=np.arange(X+1,2*X+1,dtype=np.int64)
    if npts: xs=xs[:npts]
    xf=xs.astype(np.float64)
    gam=Y/xf**3; beta=(Y%(xs*xs))/(xs*xs).astype(np.float64); alpha=(Y%xs)/xf
    Wmax=int(1.145*gam.max()**(-1/3))+3
    best=np.full(len(xs),np.inf); bk=np.zeros(len(xs),dtype=np.int64)
    for k in range(1,Wmax+1):
        v=k*k*gam+np.abs(k*beta-np.round(k*beta))
        ok=(v<best)&(k<=1.145*gam**(-1/3)+2); best[ok]=v[ok]; bk[ok]=k
    a=1-best; u=Y/xf-a; psi=(u-np.floor(u))-0.5
    cells=np.unique(bk); A={int(k):float(psi[bk==k].sum()) for k in cells}
    Ak=np.array(list(A.values())); T=np.abs(Ak).sum(); S2=(Ak**2).sum()
    xc=1.5*X; gc=Y/xc**3; K0f=1.1447*gc**(-1/3); rho=0.6925*gc**(1/3)
    N=int(round(1/(eps*rho))); Np=int(round(1.5*K0f*N)); B=(2*N+1)*(2*Np+1)
    res=dict(X=X,npts=len(xs),K0_formula=K0f,K0_occupied=len(cells),N=N,Np=Np,B=B,T=T,sum_Ak2=S2,
             cs1=math.sqrt(len(cells)*S2),cs1f=math.sqrt(K0f*S2))
    # exponential sums S(r,R), r=1..N, R=-Np..Np
    th1=np.mod(Y/xf,1.0); th2=beta
    rs=np.arange(1,N+1); V=np.exp(2j*np.pi*np.outer(th1,rs))  # X x N
    Rs=np.arange(-Np,Np+1); S=np.zeros((N,2*Np+1),dtype=np.complex128)
    ch=max(1,int(4e6//len(xs)))
    for i in range(0,len(Rs),ch):
        E2=np.exp(2j*np.pi*np.outer(Rs[i:i+ch],th2))  # ch x X
        S[:,i:i+ch]=(E2@V).T
    S2abs=np.abs(S)**2
    # full box sum includes r=0 line: S(0,R)=sum_x e(R th2); and r<0 by symmetry
    S0=np.array([np.exp(2j*np.pi*R*th2).sum() for R in Rs]); S0abs=np.abs(S0)**2
    sumB=2*S2abs.sum()+S0abs.sum()
    res['sumB_S2']=float(sumB); res['XB']=len(xs)*B; res['ratio_meansq_box']=float(sumB/(len(xs)*B))
    # cell functions at central gamma on beta grid
    bg=(np.arange(G)+0.5)/G; Wc=int(1.145*gc**(-1/3))+2
    bestg=np.full(G,np.inf); kg=np.zeros(G,dtype=np.int64)
    for k in range(1,Wc+1):
        v=k*k*gc+np.abs(k*bg-np.round(k*bg)); ok=v<bestg; bestg[ok]=v[ok]; kg[ok]=k
    ag=1-bestg; cellsg=np.unique(kg); meas={int(k):float((kg==k).mean()) for k in cellsg}
    idx=np.concatenate([np.arange(0,Np+1),np.arange(G-Np,G)])  # R=0..Np, then -Np..-1
    order=np.argsort(np.where(idx<=Np,idx,idx-G))  # sort to R=-Np..Np
    psih=1j/(2*np.pi*rs)  # psi-hat(r), r>=1
    # accumulate
    sum_w2=0.0; sum_w2_inbox=0.0; W=np.zeros_like(S2abs); sum3b=0.0; sum3a=0.0; Akf={}
    w_R0_total=np.zeros(N,dtype=np.complex128)
    for k in cellsg:
        ind=(kg==k).astype(np.float64)
        wk=np.zeros((N,2*Np+1),dtype=np.complex128); l1=0.0; l2full=0.0
        for ri,r in enumerate(rs):
            f=np.exp(-2j*np.pi*r*ag)*ind; F=np.fft.fft(f)/G
            l2full+=2*(np.abs(F)**2).sum()*abs(psih[ri])**2
            wk[ri]=psih[ri]*F[idx][order]
        l2in=2*(np.abs(wk)**2).sum()
        sum_w2+=l2full; sum_w2_inbox+=l2in
        W+=np.abs(wk)**2
        val=2*np.real((wk*S).sum()); Akf[int(k)]=float(val); sum3b+=val**2
        l1w=2*np.abs(wk).sum(); sum3a+=l1w*2*(np.abs(wk)*S2abs).sum()
        w_R0_total+=wk[:,Np]
    # r-truncation mass: sum_{|r|<=N} 1/(4 pi^2 r^2)*2 vs 1/12
    mass_r=2*(1/(4*np.pi**2*rs**2)).sum()
    res.update(dict(sum_w2_all_R=float(sum_w2),mass_r_trunc=float(mass_r),one_twelfth=1/12,sum_w2_inbox=float(sum_w2_inbox),
        sum_Ak2_frozen_fourier=float(sum3b),Ak_frozen=Akf,ratio_3b_over_true=float(sum3b/S2),
        chain3a=float(sum3a),ratio_3a_over_true=float(sum3a/S2)))
    # (4) weighted mean square
    num=2*(W*S2abs).sum(); den=len(xs)*2*W.sum()
    res['weighted_meansq']=float(num); res['weighted_diag']=float(den); res['ratio4']=float(num/den)
    # R=0 line removed
    W0=W[:,Np].copy(); num0=2*(W0*S2abs[:,Np]).sum(); den0=len(xs)*2*W0.sum()
    res['R0_line_share_of_W']=float(2*W0.sum()/(2*W.sum())); res['ratio4_R0line']=float(num0/den0)
    res['ratio4_without_R0']=float((num-num0)/(den-den0))
    # anatomy by |R| bands and by r bands
    absR=np.abs(Rs); bands={}
    for lo,hi in [(0,0),(1,10),(11,100),(101,1000),(1001,10**6)]:
        m=(absR>=lo)&(absR<=hi)
        if m.any(): bands[f"R_{lo}_{hi}"]=dict(share_W=float(W[:,m].sum()/W.sum()),ratio=float((W[:,m]*S2abs[:,m]).sum()/(len(xs)*W[:,m].sum())))
    for lo,hi in [(1,3),(4,10),(11,30),(31,10**6)]:
        m=(rs>=lo)&(rs<=hi)
        if m.any(): bands[f"r_{lo}_{hi}"]=dict(share_W=float(W[m].sum()/W.sum()),ratio=float((W[m]*S2abs[m]).sum()/(len(xs)*W[m].sum())))
    res['anatomy']=bands
    # resonance lines: nu with |r - R/k| small for some occupied k? report share of W within |r*k - R|<=1 for k in cells
    mres=np.zeros_like(W,dtype=bool)
    for k in cellsg:
        mres|= (np.abs(np.outer(rs*int(k),np.ones(len(Rs)))-np.outer(np.ones(N),Rs))<=1)
    res['resonance_lines']=dict(share_W=float(W[mres].sum()/W.sum()),ratio=float((W[mres]*S2abs[mres]).sum()/(len(xs)*W[mres].sum())),
                                ratio_off=float((W[~mres]*S2abs[~mres]).sum()/(len(xs)*W[~mres].sum())))
    # pair-form cross check of sum_B |S|^2 for small X
    if len(xs)<=4000:
        def dir_(t,M):
            t=np.mod(t,1.0); s=np.sin(np.pi*t); nm=np.sin((2*M+1)*np.pi*t)
            with np.errstate(divide='ignore',invalid='ignore'): return np.where(np.abs(s)<1e-12,2*M+1.0,nm/s)
        Gm=dir_(th1[:,None]-th1[None,:],N)*dir_(th2[:,None]-th2[None,:],Np)
        res['pairform_sumB']=float(Gm.sum())
    res['time_s']=time.time()-t0
    return res
out={}
out['X3981']=run(3981); print(json.dumps(out['X3981'],indent=1,default=str),flush=True)
out['X10000']=run(10000,5000); print(json.dumps(out['X10000'],indent=1,default=str),flush=True)
json.dump(out,open('/tmp/claude-1000/s/369893850648/scratchpad/gapH176/anatomy.json','w'),indent=1,default=str)
