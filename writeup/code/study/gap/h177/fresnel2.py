import numpy as np, json, math
Y=10**12
def psi(u): return u-np.floor(u)-0.5
def F_V(c,V):   # integral_{-V}^{V} psi(c+u^2) du, trapezoid
    u=np.linspace(-V,V,60001); return np.trapezoid(psi(c+u*u),u)
def F_full(c,M=20000):
    m=np.arange(1,M+1); return -(1/(math.pi*math.sqrt(2)))*np.sum(m**-1.5*np.sin(2*math.pi*(m*c+0.125)))
out={'blocks':{},'crossings':[]}
for X in (190000,300000,440000,700000):
    xs=np.arange(X+1,2*X+1,dtype=np.int64); xf=xs.astype(np.float64)
    gam=Y/xf**3; beta=((Y%(xs*xs))/(xs*xs)).astype(np.float64)
    Kmax=int(1.145*gam.max()**(-1/3))+3; best=np.full(len(xs),np.inf); bk=np.zeros(len(xs),dtype=np.int64)
    for k in range(1,Kmax+1):
        v=k*k*gam+np.abs(k*beta-np.round(k*beta)); ok=(v<best)&(k<=1.145*gam**(-1/3)+2); best[ok]=v[ok]; bk[ok]=k
    a=1-best; tl=psi(Y/xf-a)
    cells={int(k):int((bk==k).sum()) for k in np.unique(bk)}
    inwin=np.zeros(len(xs),dtype=bool); blk={'X':X,'n':len(xs),'gamma_c':Y/(1.5*X)**3,'K0_c':1.1447*(Y/(1.5*X)**3)**(-1/3),'ncells':len(cells),'cell_measure':{k:v/len(xs) for k,v in list(cells.items())[:8]}}
    for k in (1,2,3):
        for j in range(1,k+1):
            if math.gcd(j,k)!=1: continue
            # levels n with X < sqrt(Y/(n+j/k)) <= 2X
            nlo=int(math.floor(Y/(4*X*X)-j/k)); nhi=int(math.ceil(Y/(X*X)-j/k))+1
            for n in range(max(0,nlo),nhi+1):
                lev=n+j/k; xstar=math.sqrt(Y/lev)
                if not (X<xstar<=2*X): continue
                gs=Y/xstar**3; hw=3/math.sqrt(gs); cstar=(2*math.sqrt(Y*lev))%1.0
                lo=xstar-hw; hi=xstar+hw; clipped= lo<X+1 or hi>2*X
                sel=(xf>=lo)&(xf<=hi); selk=sel&(bk==k); inwin|=sel
                bump=float(tl[selk].sum())
                t=xf[selk]-xstar
                model=float(psi(cstar-(j/k)*xf[selk]+gs*t*t+k*k*gs+2*k*gs*np.abs(t)).sum())
                Vk=min(3.0,math.sqrt(gs)*float(np.abs(t).max())) if selk.any() else 0.0
                pred1=gs**-0.5*F_V(cstar,Vk) if k==1 else None
                pred_closed=gs**-0.5*k**-1.5*F_full((k*cstar)%1.0)
                pred_class=gs**-0.5/k*sum(F_V((cstar-j*r/k)%1.0,Vk) for r in range(k))
                out['crossings'].append(dict(X=X,k=k,j=j,n=n,xstar=xstar,gamma=gs,cstar=cstar,clipped=clipped,npts_cellk=int(selk.sum()),npts_win=int(sel.sum()),bump=bump,model=model,pred_F3=pred1,pred_closed=pred_closed,pred_class=pred_class,Vk=Vk,F_full=float(F_full(cstar)) if k==1 else None))
    blk['tilted_total']=float(tl.sum()); blk['inside_windows']=float(tl[inwin].sum()); blk['E_outside']=float(tl[~inwin].sum()); blk['n_outside']=int((~inwin).sum())
    blk['A1']=float(tl[bk==1].sum()); blk['sum_abs_Ak']=float(sum(abs(tl[bk==k].sum()) for k in cells))
    blk['budget_mu_block']=0.6925*Y**(1/3)*math.log(2)
    out['blocks'][X]=blk; print(X,{k:(round(v,3) if isinstance(v,float) else v) for k,v in blk.items() if k!='cell_measure'},flush=True)
# evaluate predictions
cr=[c for c in out['crossings'] if not c['clipped']]
k1=[c for c in cr if c['k']==1 and abs(c['pred_F3'])>=0.1*c['gamma']**-0.5]
rel=[abs(c['bump']/c['pred_F3']-1) for c in k1]
b=np.array([c['bump'] for c in k1]); p=np.array([c['pred_F3'] for c in k1])
slope=float((b*p).sum()/(p*p).sum()); corr=float(np.corrcoef(b,p)[0,1]) if len(b)>2 else None
P1=dict(n=len(k1),median_rel=float(np.median(rel)) if rel else None,slope=slope,corr=corr)
P2a={}
for k in (1,2,3):
    ck=[c for c in cr if c['k']==k]; ok=[abs(c['model']-c['bump'])<=0.1*abs(c['bump'])+2 for c in ck]
    P2a[k]=dict(n=len(ck),frac_ok=float(np.mean(ok)) if ok else None)
P2b={}
for k in (2,3):
    ck=[c for c in cr if c['k']==k]; ok=[abs(c['pred_class']-c['bump'])<=0.25*abs(c['bump'])+2 for c in ck]
    res=[c for c in ck if c['Vk']>=2]; ok2=[abs(c['pred_closed']-c['bump'])<=0.25*abs(c['bump']) for c in res]
    P2b[k]=dict(n=len(ck),frac_ok_class=float(np.mean(ok)) if ok else None,n_resolved=len(res),frac_ok_closed=float(np.mean(ok2)) if ok2 else None)
allk1=[c for c in cr if c['k']==1]
P4=float(np.sqrt(np.mean([(c['bump']*c['gamma']**0.5)**2 for c in allk1])))
P3={X:(abs(blk['E_outside'])<=480) for X,blk in out['blocks'].items()}
out['P1']=P1; out['P2a']=P2a; out['P2b']=P2b; out['P3']=P3; out['P4_rms']=P4
print('P1',P1); print('P2a',P2a); print('P2b',P2b); print('P3',P3,{X:round(b['E_outside'],1) for X,b in out['blocks'].items()}); print('P4',P4)
json.dump(out,open('fresnel2.json','w'),indent=1,default=str)
