import numpy as np, math, cmath, sys, time
from scipy.special import loggamma
from scipy.optimize import brentq
from lzeros import hurwitz
from lreal import kron
REAL=(1,-3,-4,12,8,-8,24,-24)
PSI={1:1,2:1j,4:-1,3:-1j,0:0}
def chi_val(d,k,m):
    """primitive character: Kronecker (d/m) times psi^k(m), psi mod 5 with psi(2) = i"""
    v=kron(d,m)
    if k: v=v*(PSI[m%5]**k if m%5 else 0)
    return v
def conductor(d,k): return abs(d)*(5 if k else 1)
def parity(d,k):   # 0 if chi(-1) = 1
    v=chi_val(d,k,conductor(d,k)-1) if conductor(d,k)>1 else 1
    return 0 if abs(v-1)<1e-9 else 1
def make(d,k):
    q=conductor(d,k); par=parity(d,k)
    res=[(a,chi_val(d,k,a)) for a in range(1,q+1) if chi_val(d,k,a)!=0]
    def L(t):
        t=np.atleast_1d(np.asarray(t,dtype=float)); s=0.5+1j*t
        N=int(max(40,np.abs(t).max()/2.5+30)); out=0
        for a,c in res: out=out+c*hurwitz(s,a/q,N)
        return np.exp(-s*math.log(q))*out
    def theta(t):
        t=np.asarray(t,dtype=float)
        return 0.5*t*math.log(q/math.pi)+np.imag(loggamma((0.5+par)/2+0.5j*t))
    w0=np.exp(1j*theta(np.array([1.37])))*L(np.array([1.37])); phi=cmath.phase(w0[0])
    def Z(t):
        t=np.atleast_1d(np.asarray(t,dtype=float)); return np.real(np.exp(-1j*phi)*np.exp(1j*theta(t))*L(t))
    def imag_check(t):
        t=np.atleast_1d(np.asarray(t,dtype=float)); return np.abs(np.imag(np.exp(-1j*phi)*np.exp(1j*theta(t))*L(t))).max()
    return Z,imag_check
def zeros(d,k,T,step=0.02):
    Z,chk=make(d,k); out=[]
    lo=-T if k in (1,3) else 0.05
    grid=np.arange(lo,T,step); prev_t=grid[0]; prev=Z(grid[0])[0]
    for a in range(1,len(grid),400):
        ts=grid[a:a+400]; zs=Z(ts)
        for tt,zz in zip(ts,zs):
            if prev*zz<0: out.append(brentq(lambda u:Z(u)[0],prev_t,tt,xtol=1e-9))
            prev_t,prev=tt,zz
    return np.array(out),chk(np.array([7.3,-33.1,55.5]))
if __name__=="__main__":
    T=float(sys.argv[1]); t0=time.time(); allz={}; tot=0
    for d in REAL:
        for k in (0,1,2):               # k = 3 is the conjugate of k = 1: its zeros are the negatives
            if d==1 and k==0: continue
            z,im=zeros(d,k,T); allz[(d,k)]=z; tot+=len(z) if k!=1 else 2*len(z)//2
            if im>1e-6: print("WARNING imaginary part",d,k,im)
    np.save("zeros120.npy",{f"{d},{k}":z for (d,k),z in allz.items()},allow_pickle=True)
    q=5; z=allz[(1,1)]
    print(f"{len(allz)} zero sets to height {T:.0f} in {time.time()-t0:.0f}s; complex character mod 5: {len(z)} zeros in [-T, T], lowest |gamma| {np.abs(z).min():.6f}, first positive ones {np.round(z[z>0][:3],6)}; real mod 5: {np.round(allz[(1,2)][:3],6)}")
