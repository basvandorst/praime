# h181: constants of the envelope h_gamma and the smooth-cell piece S on blocks.
import numpy as np, json, math, sys, time
t0=time.time(); out={}
def envelope(gamma, M):
    """h_gamma on grid beta=i/M (i<M), argmin k, exact piecewise-linear structure sampled."""
    beta=np.arange(M)/M
    W=int(1.145*gamma**(-1/3))+2
    h=np.full(M,np.inf); kstar=np.zeros(M,dtype=np.int64)
    for k in range(1,W+1):
        kb=k*beta; v=k*k*gamma+np.abs(kb-np.round(kb))
        m=v<h; h[m]=v[m]; kstar[m]=k
    return beta,h,kstar
# (a) constants
consts=[]
for gamma in (1e-3,1e-4,1e-5,1e-6):
    M=1<<22
    beta,h,ks=envelope(gamma,M)
    rho=h.mean()                      # Riemann sum, periodic -> spectrally accurate for piecewise linear? error ~ J*d^2/8
    Phi=h-rho; A=np.cumsum(Phi)/M; supA=float(np.abs(A).max())
    k2=ks.astype(float)**2; rhop=k2.mean(); Ap=np.cumsum(k2-rhop)/M; supAp=float(np.abs(Ap).max())
    TV=float(np.abs(np.diff(h)).sum()+abs(h[0]-h[-1]))
    slope=np.diff(np.concatenate([h,h[:1]]))*M
    J=float(np.abs(np.diff(np.concatenate([slope,slope[:1]]))).sum())
    K0=1.1447*gamma**(-1/3); T0=(1.5)**(2/3)*gamma**(1/3)
    d=dict(gamma=gamma,K0=K0,rho=rho,rho_over_g13=rho/gamma**(1/3),supA=supA,cA=supA/gamma**(2/3),
           rhop=rhop,rhop_over=rhop*gamma**(2/3),supAp=supAp,cAp=supAp*gamma**(1/3),TV=TV,cTV=TV*gamma**(1/3),
           J=J,cJ=J*gamma,maxslope=float(np.abs(slope).max()),T0=T0,maxh=float(h.max()))
    consts.append(d); print({k:(round(v,5) if isinstance(v,float) else v) for k,v in d.items()},flush=True)
out['constants']=consts
# (b) S on blocks
def rho_exact(gamma,M=1<<20):
    beta,h,ks=envelope(gamma,M); return h.mean()
def S_block(Y,e,cap=20000):
    X=int(round(Y**e)); n=min(X,cap); xs=np.arange(X+1,X+1+n,dtype=np.float64)
    g=Y/xs**3; bp=np.mod(Y/xs**2,1.0)
    W=int(1.145*g.min()**(-1/3))+2
    h=np.full(n,np.inf)
    for k in range(1,W+1):
        kb=k*bp; v=k*k*g+np.abs(kb-np.round(kb)); h=np.minimum(h,v)
    # rho(gamma_x): exact samples on a log grid, cubic interpolation of rho/gamma^(1/3) in log gamma
    gs=np.exp(np.linspace(math.log(g.min()),math.log(g.max()),241))
    rs=np.array([rho_exact(gg) for gg in gs])/gs**(1/3)
    from scipy.interpolate import CubicSpline
    cs=CubicSpline(np.log(gs),rs)
    # held-out accuracy check
    gt=np.exp(np.linspace(math.log(g.min()),math.log(g.max()),23)[1:-1]+0.5*(np.log(g.max())-np.log(g.min()))/240)
    err=max(abs(cs(math.log(gg))-rho_exact(gg)/gg**(1/3)) for gg in gt)
    rho_x=cs(np.log(g))*g**(1/3)
    S=float((h-rho_x).sum()); interp_err_total=float(err*(g**(1/3)).sum())
    sweeps=0.75*Y/X**2 if n==X else Y/X**2-Y/(X+n)**2
    K0=1.1447*X*Y**(-1/3); mu_block=0.4805*Y**(1/3)*math.log((X+n)/X)/math.log(2)
    return dict(Y=Y,e=e,X=X,npts=n,whole_block=(n==X),S=S,interp_err_bound=interp_err_total,sweeps=sweeps,K0=K0,
                mu_block=mu_block,bound=0.4*sweeps+ (3.06*consts[-1]['cA']+1.82*consts[-1]['cAp']+1.75*consts[-1]['cA'])*K0+2*consts[-1]['T0'] )
blocks=[]
for Y in (10**8,10**9):
    for e in (0.36,0.40,0.45,0.50):
        d=S_block(Y,e); blocks.append(d); print({k:(round(v,4) if isinstance(v,float) else v) for k,v in d.items()},flush=True)
out['blocks']=blocks; out['secs']=time.time()-t0
json.dump(out,open('/tmp/claude-1000/s/369893850648/scratchpad/gapH181/check_S.json','w'),indent=1)
print('secs',out['secs'])
