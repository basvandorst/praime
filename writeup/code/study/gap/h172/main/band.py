import numpy as np, json, math
def dirich(t,N):
    t=np.mod(t,1.0); s=np.sin(np.pi*t); num=np.sin((2*N+1)*np.pi*t)
    with np.errstate(divide='ignore',invalid='ignore'):
        return np.where(np.abs(s)<1e-12,2*N+1.0,num/s)
def lam(xs,Y,N,Np):
    th1=np.mod(Y/xs,1.0); th2=np.mod(Y/xs**2,1.0)
    G=dirich(th1[:,None]-th1[None,:],N)*dirich(th2[:,None]-th2[None,:],Np)
    return float(np.linalg.eigvalsh(G)[-1])
Y=10**7; eps=0.25; out=[]
for e in (0.36,0.40,0.45,0.50):
    X=int(Y**e); gamma=Y/X**3; K0=1.1447*gamma**(-1/3); rho=0.6925*gamma**(1/3)
    N=int(round(1/(eps*rho))); Np=int(round(1.5*K0*N)); B=(2*N+1)*(2*Np+1); m=1/(2*gamma*Np)
    L=min(X,3000)
    # window 1: start of block; window 2: around x where Y/x^2 is nearest an integer (bad cluster)
    xs_all=np.arange(X+1,2*X+1,dtype=np.float64); d=np.abs(np.mod(Y/xs_all**2+0.5,1.0)-0.5)
    xb=int(xs_all[np.argmin(d)]); lo=max(X+1,xb-L//2); xs2=np.arange(lo,lo+L,dtype=np.float64)
    r1=lam(xs_all[:L],Y,N,Np)/B; r2=lam(xs2,Y,N,Np)/B
    out.append(dict(e=e,X=X,K0=K0,N=N,Np=Np,B=B,m=m,L=L,ratio_start=r1,ratio_badcluster=r2,xbad=xb,min_dist=float(d.min())))
    print(out[-1],flush=True)
json.dump(out,open('/tmp/claude-1000/s/369893850648/scratchpad/h172main/band.json','w'),indent=1)
