import numpy as np, math, cmath, sys, time, pickle, os
from scipy.special import loggamma
from scipy.optimize import brentq
from lzeros import hurwitz
from lreal import kron
D8=(1,-4,8,-8)
PSI5={1:0,2:1,4:2,3:3}                 # exponent of the generator 2 mod 5
OM7={1:0,3:1,2:2,6:3,4:4,5:5}          # exponent of the generator 3 mod 7
def chi_val(c,m):
    d8,k3,k5,k7=c
    v=kron(d8,m)
    if v==0: return 0
    if k3:
        if m%3==0: return 0
        v*=kron(-3,m)
    if k5:
        if m%5==0: return 0
        v*=cmath.exp(2j*math.pi*k5*PSI5[m%5]/4)
    if k7:
        if m%7==0: return 0
        v*=cmath.exp(2j*math.pi*k7*OM7[m%7]/6)
    return v
def conductor(c):
    d8,k3,k5,k7=c
    return abs(d8)*(3 if k3 else 1)*(5 if k5 else 1)*(7 if k7 else 1)
def is_real(c): return c[2] in (0,2) and c[3] in (0,3)
def conj(c): return (c[0],c[1],(-c[2])%4,(-c[3])%6)
CHARS=[(d,a,b,e) for d in D8 for a in (0,1) for b in range(4) for e in range(6)]
def make(c):
    q=conductor(c)
    vm1=chi_val(c,q-1) if q>1 else 1
    par=0 if abs(vm1-1)<1e-9 else 1
    res=[(a,chi_val(c,a)) for a in range(1,q+1) if chi_val(c,a)!=0]
    A=np.array([a/q for a,_ in res]); C=np.array([v for _,v in res])
    def L(t):
        t=np.atleast_1d(np.asarray(t,dtype=float)); s=0.5+1j*t
        N=int(max(40,np.abs(t).max()/2.5+30)); out=0
        for a,cv in zip(A,C): out=out+cv*hurwitz(s,a,N)
        return np.exp(-s*math.log(q))*out
    def theta(t):
        t=np.asarray(t,dtype=float)
        return 0.5*t*math.log(q/math.pi)+np.imag(loggamma((0.5+par)/2+0.5j*t))
    w0=np.exp(1j*theta(np.array([1.37])))*L(np.array([1.37])); phi=cmath.phase(w0[0])
    def Zc(t):
        t=np.atleast_1d(np.asarray(t,dtype=float)); return np.exp(-1j*phi)*np.exp(1j*theta(t))*L(t)
    return Zc
def zeros(c,T,step=0.02):
    Zc=make(c); out=[]
    grid=np.arange(-T if not is_real(c) else 0.03,T,step)
    vals=np.concatenate([Zc(grid[a:a+500]) for a in range(0,len(grid),500)])
    im=np.abs(vals.imag).max(); z=vals.real
    idx=np.nonzero(z[:-1]*z[1:]<0)[0]
    for i in idx: out.append(brentq(lambda u:Zc(u)[0].real,grid[i],grid[i+1],xtol=1e-9))
    return np.array(out),im
if __name__=="__main__":
    T=float(sys.argv[1]); part=int(sys.argv[2]); nparts=int(sys.argv[3]); t0=time.time()
    fn=f"zeros840_{part}.pkl"; done={}
    todo=[c for c in CHARS if c!=(1,0,0,0) and (is_real(c) or c<=conj(c))]
    todo=[c for i,c in enumerate(todo) if i%nparts==part]
    worst=0
    for c in todo:
        z,im=zeros(c,T); done[c]=z; worst=max(worst,im)
        if time.time()-t0>520: print("time limit, stopping early"); break
    pickle.dump(done,open(fn,"wb"))
    print(f"part {part}: {len(done)}/{len(todo)} zero sets to height {T:.0f}, largest imaginary part {worst:.1e}, {sum(len(z) for z in done.values())} zeros, {time.time()-t0:.0f}s")
