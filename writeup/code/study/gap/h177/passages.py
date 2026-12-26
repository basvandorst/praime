import numpy as np, json, math, sys
Y=10**12; X=int(sys.argv[1])
def psi(u): return u-np.floor(u)-0.5
U=np.linspace(-1,1,4001)  # scaled grid, rescaled per V
def F_V_vec(cs,V):  # cs array of phases, one V
    u=U*V; vals=psi(cs[:,None]+(u*u)[None,:]); return np.trapezoid(vals,u,axis=1)
xs=np.arange(X+1,2*X+1,dtype=np.int64); xf=xs.astype(np.float64)
gam=Y/xf**3; beta=((Y%(xs*xs))/(xs*xs)).astype(np.float64)
Kmax=int(1.145*gam.max()**(-1/3))+3; best=np.full(len(xs),np.inf); bk=np.zeros(len(xs),dtype=np.int64)
for k in range(1,Kmax+1):
    v=k*k*gam+np.abs(k*beta-np.round(k*beta)); ok=(v<best)&(k<=1.145*gam**(-1/3)+2); best[ok]=v[ok]; bk[ok]=k
a=1-best; tl=psi(Y/xf-a)
jj=np.mod(np.round(bk*beta).astype(np.int64),bk); yx2=Y/xf**2; nn=np.round(yx2-jj/bk).astype(np.int64)
key=bk*10**12+nn*10**3+jj  # unique group key (n < 1e9, j < 1e3)
order=np.argsort(key,kind='stable'); ks=key[order]; bounds=np.flatnonzero(np.diff(ks))+1; starts=np.r_[0,bounds]; ends=np.r_[bounds,len(ks)]
groups=[]; 
for s,e in zip(starts,ends):
    idx=order[s:e]; k=int(bk[idx[0]]); n=int(nn[idx[0]]); j=int(jj[idx[0]]); L=n+j/k
    if L<=0: continue
    xstar=math.sqrt(Y/L); gs=Y/xstar**3; c0=(2*math.sqrt(Y*L))%1.0
    t=xf[idx]-xstar; V=math.sqrt(gs)*float(np.abs(t).max()); bump=float(tl[idx].sum())
    cs=np.array([(c0-j*r/k)%1.0 for r in range(k)]); pred=gs**-0.5/k*float(F_V_vec(cs,V).sum())
    groups.append((k,n,j,len(idx),gs,V,bump,pred))
g=np.array([(k,npts,gs,V,b,p) for k,n,j,npts,gs,V,b,p in groups],dtype=float)
k=g[:,0]; npts=g[:,1]; gs=g[:,2]; V=g[:,3]; b=g[:,4]; p=g[:,5]
res={'X':X,'n':len(xs),'K0_c':1.1447*(Y/(1.5*X)**3)**(-1/3),'groups':len(groups),'tilted_total':float(tl.sum()),'sum_bumps':float(b.sum()),'sum_pred':float(p.sum()),
 'sum_abs_bumps':float(np.abs(b).sum()),'sum_abs_pred':float(np.abs(p).sum()),'mu_block':0.6925*Y**(1/3)*math.log(2),'rms_resid':float(np.sqrt(np.mean((b-p)**2))),'rms_bump':float(np.sqrt(np.mean(b*b)))}
for lo,hi in [(1,1),(2,3),(4,8),(9,20),(21,50),(51,200)]:
    m=(k>=lo)&(k<=hi)
    if m.any(): res[f'k{lo}-{hi}']=dict(groups=int(m.sum()),points=int(npts[m].sum()),mean_V=float(V[m].mean()),sum_bump=float(b[m].sum()),sum_abs_bump=float(np.abs(b[m]).sum()),sum_abs_pred=float(np.abs(p[m]).sum()),corr=float(np.corrcoef(b[m],p[m])[0,1]) if m.sum()>2 else None,slope=float((b[m]*p[m]).sum()/max(1e-9,(p[m]*p[m]).sum())),rms_resid=float(np.sqrt(np.mean((b[m]-p[m])**2))),rms_bump=float(np.sqrt(np.mean(b[m]**2))))
print(json.dumps(res,indent=1)); json.dump(res,open(f'passages_{X}.json','w'),indent=1)
