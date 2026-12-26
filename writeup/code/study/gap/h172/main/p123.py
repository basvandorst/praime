import numpy as np, json, math
out={}
# P1/P2: Gram matrix largest eigenvalue
def dirich(t,N):
    t=np.mod(t,1.0); s=np.sin(np.pi*t)
    num=np.sin((2*N+1)*np.pi*t)
    with np.errstate(divide='ignore',invalid='ignore'):
        d=np.where(np.abs(s)<1e-12,2*N+1.0,num/s)
    return d
Y=10**7; X=int(Y**0.5); xs=np.arange(X+1,2*X+1,dtype=np.float64)
th1=np.mod(Y/xs,1.0); th2=np.mod(Y/xs**2,1.0)
d1=th1[:,None]-th1[None,:]; d2=th2[:,None]-th2[None,:]
def lam(N,Np):
    G=dirich(d1,N)*dirich(d2,Np)
    ev=np.linalg.eigvalsh(G); return float(ev[-1]), (2*N+1)*(2*Np+1)
gamma=Y/X**3; K0=1.1447*gamma**(-1/3); rho=0.6925*gamma**(1/3); eps=0.25
N=int(round(1/(eps*rho))); Np=int(round(1.5*K0*N))
out['params']=dict(Y=Y,X=X,gamma=gamma,K0=K0,rho=rho,N=N,Np=Np)
l,B=lam(N,Np); out['P1']=dict(lam=l,B=B,ratio=l/B)
out['P2']={}
for Np2 in (100,200,400):
    l,B=lam(N,Np2); m=1/(2*gamma*Np2); out['P2'][Np2]=dict(lam=l,B=B,ratio=l/B,m=m)
print(json.dumps(out,indent=1))
# P3: cell sums at Y=1e8, X=Y^0.45
Y=10**8; X=int(round(Y**0.45)); A={}
for x in range(X+1,2*X+1):
    g=Y/x**3; b=(Y% (x*x))/(x*x); W=int(1.145*g**(-1/3))+2
    best=None
    for k in range(1,W+1):
        v=k*k*g+abs(k*b-round(k*b))
        if best is None or v<best[0]: best=(v,k)
    a=1-best[0]; u=Y/x - a; psi=(u-math.floor(u))-0.5
    A[best[1]]=A.get(best[1],0.0)+psi
Ak=np.array(list(A.values())); K0=1.1447*(Y/X**3)**(-1/3)
res=dict(X=X,K0=K0,ncells=len(A),sum_abs=float(np.abs(Ak).sum()),sqrtK0sum2=float(math.sqrt(K0*(Ak**2).sum())),sum2=float((Ak**2).sum()),X12=X/12)
res['ratio_cs']=res['sum_abs']/res['sqrtK0sum2']; res['ratio_sum2_X12']=res['sum2']/res['X12']
print(json.dumps(res,indent=1)); out['P3']=res
json.dump(out,open('/tmp/claude-1000/s/369893850648/scratchpad/h172main/p123.json','w'),indent=1)
