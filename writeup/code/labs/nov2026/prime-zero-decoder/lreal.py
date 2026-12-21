import numpy as np, math, sys, time
from scipy.special import loggamma
from scipy.optimize import brentq
from lzeros import hurwitz
def kron(d,n):
    """Kronecker symbol (d/n) for n >= 1"""
    if n==0: return 1 if abs(d)==1 else 0
    r=1
    v=0
    while n%2==0: n//=2; v+=1
    if v:
        if d%2==0: return 0
        if v%2 and d%8 in (3,5): r=-r
    a=d%n if n>1 else 0
    if n==1: return r
    # Jacobi (d/n), n odd > 1
    a=d%n; m=n
    while a:
        while a%2==0:
            a//=2
            if m%8 in (3,5): r=-r
        a,m=m,a
        if a%4==3 and m%4==3: r=-r
        a%=m
    return r if m==1 else 0
def make(d):
    q=abs(d); par=0 if d>0 else 1
    res=[(a,kron(d,a)) for a in range(1,q+1) if kron(d,a)!=0]
    def L(t):
        t=np.atleast_1d(np.asarray(t,dtype=float)); s=0.5+1j*t
        N=int(max(40,t.max()/2.5+30)); out=0
        for a,c in res: out=out+c*hurwitz(s,a/q,N)
        return np.exp(-s*math.log(q))*out
    def theta(t):
        t=np.asarray(t,dtype=float)
        return 0.5*t*math.log(q/math.pi)+np.imag(loggamma((0.5+par)/2+0.5j*t))
    def Z(t):
        t=np.atleast_1d(np.asarray(t,dtype=float)); return np.real(np.exp(1j*theta(t))*L(t))
    return Z,L,theta
def zeros(d,TMAX,step=0.02):
    Z,L,theta=make(d); out=[]; lo=0.3; prev_t=lo; prev=Z(lo)[0]
    grid=np.arange(lo+step,TMAX,step)
    for a in range(0,len(grid),400):
        ts=grid[a:a+400]; zs=Z(ts)
        for tt,zz in zip(ts,zs):
            if prev*zz<0: out.append(brentq(lambda u:Z(u)[0],prev_t,tt,xtol=1e-9))
            prev_t,prev=tt,zz
    return np.array(out)
if __name__=="__main__":
    TMAX=float(sys.argv[1])
    for d in (-3,12,8,-8,24,-24):
        t0=time.time(); Z,L,theta=make(d)
        im=np.abs(np.imag(np.exp(1j*theta(np.array([7.3,55.1])))*L(np.array([7.3,55.1])))).max()
        z=zeros(d,TMAX); np.savetxt(f"zeros_d{d}.txt",z,fmt="%.9f")
        q=abs(d); T=z[-1]; exp_=T/(2*math.pi)*math.log(q*T/(2*math.pi*math.e))
        print(f"d={d:4d}: imaginary part check {im:.1e}; {len(z)} zeros up to {T:.2f} (counting formula {exp_:.1f}); first three {np.round(z[:3],6)}  [{time.time()-t0:.0f}s]",flush=True)
