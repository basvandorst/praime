import numpy as np, json, math, sys
Y=1e12; X=1e6; out={}
def wsum(a,b,Np):
    # sum_{dR=a..b, |dR|<=2Np} (2Np+1-|dR|)
    a=max(a,-2*Np); b=min(b,2*Np)
    if a>b: return 0.0
    dR=np.arange(a,b+1); return float((2*Np+1-np.abs(dR)).sum())
def formula_count(L,g,N,Np,delta):
    tot=0.0; d0=0.0; adm=0
    for dh in range(-2*N,2*N+1):
        u0=math.fmod(dh*L,1.0)
        c=0.0
        for k in (-1,0,1):
            lo=math.ceil((k-u0-delta)/(2*g)); hi=math.floor((k-u0+delta)/(2*g))
            c+=wsum(lo,hi,Np)
        c*=(2*N+1-abs(dh)); tot+=c
        if dh==0: d0=c
        elif c>0: adm+=1
    return tot,d0,adm
def direct_count(L,g,N,Np,delta):
    h=np.arange(-N,N+1); R=np.arange(-Np,Np+1)
    f=np.mod(h[:,None]*L+2*R[None,:]*g,1.0).ravel(); f.sort()
    ext=np.concatenate([f-1,f,f+1])
    lo=np.searchsorted(ext,f-delta,'left'); hi=np.searchsorted(ext,f+delta,'right')
    return float((hi-lo).sum())
K0=1.1447*(Y/X**3)**(-1/3); gam=Y/X**3
# test box
xI=1.3e6; L=Y/xI**2; g=Y/xI**3; N=40; Np=int(round(1.5*K0*N))
Mp=(X/(6*gam))**(1/3); delta=1/Mp; m=delta/(2*g); B=(2*N+1)*(2*Np+1)
fc,d0,adm=formula_count(L,g,N,Np,delta); dc=direct_count(L,g,N,Np,delta)
out['test']=dict(xI=xI,L=L,g=g,N=N,Np=Np,K0=K0,Mp=Mp,delta=delta,m=m,B=B,formula=fc,direct=dc,
  Bcluster=B*(2*m+1),formula_over_Bcluster=fc/(B*(2*m+1)),factor_tot_over_diag=fc/d0,admissible_dh=adm,pred_8NNpg=8*N*Np*g)
print(json.dumps(out['test'],indent=1),flush=True)
# realistic box over the block
eps=0.25; rho=0.6925*gam**(1/3); N=int(round(1/(eps*rho))); Np=int(round(1.5*K0*N))
res=[]
for xI in np.linspace(X*1.01,2*X*0.99,60):
    L=Y/xI**2; g=Y/xI**3; Mp=(xI/(6*g))**(1/3); delta=1/Mp; m=delta/(2*g); B=(2*N+1)*(2*Np+1)
    tot,d0,adm=formula_count(L,g,N,Np,delta)
    res.append(dict(xI=float(xI),Lfrac=float(L%1),factor=tot/d0,N1_over_Bcluster=tot/(B*(2*m+1)),m=float(m),adm=adm))
fac=np.array([r['factor'] for r in res])
out['realistic']=dict(N=N,Np=Np,eps=eps,pred_1plus8NNpg=1+8*N*Np*gam,pred_1plus4NNpg=1+4*N*Np*gam,mean_factor=float(fac.mean()),min=float(fac.min()),max=float(fac.max()),median=float(np.median(fac)),samples=res)
print(json.dumps({k:v for k,v in out['realistic'].items() if k!='samples'},indent=1))
json.dump(out,open('/tmp/claude-1000/s/369893850648/scratchpad/gapH187/spacing.json','w'),indent=1)
