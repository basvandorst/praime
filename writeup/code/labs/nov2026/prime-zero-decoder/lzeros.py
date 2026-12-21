import numpy as np, math, sys, time
from scipy.special import loggamma
from scipy.optimize import brentq
B2=[1/6,-1/30,1/42,-1/30,5/66,-691/2730,7/6]   # B2, B4, ...
def hurwitz(s,a,N):
    """zeta(s,a) for an array of complex s, Euler-Maclaurin with N terms"""
    n=np.arange(N)+a
    out=np.exp(-np.outer(s,np.log(n))).sum(axis=1)
    x=N+a; lx=math.log(x)
    out+=np.exp((1-s)*lx)/(s-1)+0.5*np.exp(-s*lx)
    term=s*np.exp((-s-1)*lx); fact=2.0
    for k,b in enumerate(B2):
        out+=b/fact*term
        term=term*(s+2*k+1)*(s+2*k+2)/x**2; fact*=(2*k+3)*(2*k+4)
    return out
def Lchi4(t):
    t=np.atleast_1d(np.asarray(t,dtype=float)); s=0.5+1j*t
    N=int(max(40,t.max()/2.5+30))
    return np.exp(-s*math.log(4))*(hurwitz(s,0.25,N)-hurwitz(s,0.75,N))
def theta4(t):
    t=np.asarray(t,dtype=float)
    return 0.5*t*math.log(4/math.pi)+np.imag(loggamma(0.75+0.5j*t))
def Z4(t):
    t=np.atleast_1d(np.asarray(t,dtype=float))
    return np.real(np.exp(1j*theta4(t))*Lchi4(t))
if __name__=="__main__":
    TMAX=float(sys.argv[1]); t0=time.time()
    print("check: |imag part| of e^{i theta} L at t=7.3, 100.7:",np.abs(np.imag(np.exp(1j*theta4(np.array([7.3,100.7])))*Lchi4(np.array([7.3,100.7])))))
    zeros=[]; step=0.02; lo=0.5; prev_t=lo; prev=Z4(lo)[0]
    chunk=400
    grid=np.arange(lo+step,TMAX,step)
    for a in range(0,len(grid),chunk):
        ts=grid[a:a+chunk]; zs=Z4(ts)
        for tt,zz in zip(ts,zs):
            if prev*zz<0: zeros.append(brentq(lambda u:Z4(u)[0],prev_t,tt,xtol=1e-9))
            prev_t,prev=tt,zz
    zeros=np.array(zeros); np.savetxt("zeros_chi4.txt",zeros,fmt="%.9f")
    T=zeros[-1]; expect=T/(2*math.pi)*math.log(4*T/(2*math.pi*math.e))
    print(f"{len(zeros)} zeros of L(s, chi_-4) up to {T:.3f}; main term of the counting formula {expect:.1f}; first five {zeros[:5]}  [{time.time()-t0:.0f}s]")
