import numpy as np, math, json, sys, time
from sympy import isprime, factorint
rng=np.random.default_rng(1143)
CP=0.6925430942
# ---- exact rho(gamma) by envelope on a grid, spline in log gamma
def rho_exact(g, G=2**20):
    b=(np.arange(G)+0.5)/G; W=int(1.145*g**(-1/3))+2
    h=np.full(G,np.inf)
    for k in range(1,W+1):
        kb=k*b; d=np.abs(kb-np.round(kb)); h=np.minimum(h,k*k*g+d)
    return h.mean()
gs=np.logspace(-6.5,-3.5,31); rs=np.array([rho_exact(g) for g in gs])
lg=np.log(gs); lr=np.log(rs/gs**(1/3))
def rho(g):  # interpolate rho/gamma^(1/3) in log gamma
    return np.exp(np.interp(np.log(g),lg,lr))*g**(1/3)
rho_check=dict(ratio_min=float((rs/gs**(1/3)).min()),ratio_max=float((rs/gs**(1/3)).max()))
# ---- three-term vertex count on a block
def psi(u): return u-np.floor(u)-0.5
def Vblock(Y,xlo,xhi):
    x=np.arange(xlo+1,xhi+1,dtype=np.float64)
    g=Y/x**3; r=(Y%(x.astype(np.int64)**2)).astype(np.float64)/x**2  # beta' exact
    W=int(1.145*g.max()**(-1/3))+2
    m=np.full(x.shape,np.inf)
    for k in range(1,W+1):
        kb=k*r; m=np.minimum(m,k*k*g+np.abs(kb-np.round(kb)))
    a=1-m
    yx=(Y%x.astype(np.int64))/x  # {Y/x} exact
    L=(1-a)+psi(yx)-psi(yx-a)
    return float(L.sum()), float(rho(g).sum()), len(x)
def hullV(Y,xlo,xhi):
    a=np.arange(xlo+1,xhi+1,dtype=np.int64); b=(Y//a)+1; hull=[]
    for p in zip(a.tolist(),b.tolist()):
        while len(hull)>=2:
            o,q=hull[-2],hull[-1]
            if (q[0]-o[0])*(p[1]-o[1])-(q[1]-o[1])*(p[0]-o[0])<=0: hull.pop()
            else: break
        hull.append(p)
    return len(hull)
def blocks(Y):
    A=int(math.isqrt(Y)); XB=int(Y**0.46)
    return [(A//2,A),(XB,2*XB)]
# ---- families
lo,hi=10**9,int(1.1e9)
fam={}
fam['F1_random']=sorted(rng.integers(lo,hi,300).tolist())
ts=range(math.isqrt(lo)+1,math.isqrt(hi)+1)
fam['F2_t2']=[t*t for t in ts]
fam['F3_2t2']=[2*t*t for t in range(math.isqrt(lo//2)+1,math.isqrt(hi//2)+1)]
fam['F4_t2pm1']=[t*t-1 for t in ts]+[t*t+1 for t in ts]
sm=[]
for a in range(0,31):
  for b in range(0,20):
    for c in range(0,14):
      for d in range(0,12):
        v=2**a*3**b*5**c*7**d
        if lo<=v<hi: sm.append(v)
fam['F5_smooth']=sorted(set(sm+list(range((lo//720720+1)*720720,hi,720720))))
f6=[]
for k in (2,3,5,6):
    f6+= [k*s*s for s in range(math.isqrt(lo//k)+1,math.isqrt(hi//k)+1)]
fam['F6_ks2']=sorted(f6)
fam['F7_t2pt']=[t*t+t for t in ts]
pr=[]; y=lo+1
while len(pr)<300:
    y=int(rng.integers(lo,hi))|1
    if isprime(y): pr.append(y)
fam['F8_primes']=sorted(pr)
# cap family sizes
for k in fam:
    if len(fam[k])>400: fam[k]=sorted(rng.choice(fam[k],400,replace=False).tolist())
print({k:len(v) for k,v in fam.items()},flush=True)
# ---- hull check on 3 Y
chk=[]
for Y in fam['F1_random'][:3]:
    for (xlo,xhi) in blocks(Y):
        V3,_,n=Vblock(Y,xlo,xhi); Vh=hullV(Y,xlo,xhi); chk.append((Y,xlo,xhi,V3,Vh))
print("hullcheck",chk,flush=True)
# ---- main
t0=time.time(); res={}
for name,Ys in fam.items():
    rows=[]
    for Y in Ys:
        mu=CP*Y**(1/3)*math.log(2); d=[]
        for (xlo,xhi) in blocks(Y):
            V,R,n=Vblock(Y,xlo,xhi); d.append((V-R)/mu)
        rows.append((Y,d[0],d[1]))
    res[name]=rows
    arr=np.array([[r[1],r[2]] for r in rows])
    print(name,len(rows),"meanA %.4f sdA %.4f minA %.4f maxA %.4f | meanB %.4f sdB %.4f minB %.4f maxB %.4f"%(arr[:,0].mean(),arr[:,0].std(),arr[:,0].min(),arr[:,0].max(),arr[:,1].mean(),arr[:,1].std(),arr[:,1].min(),arr[:,1].max()),"t=%.0f"%(time.time()-t0),flush=True)
json.dump(dict(rho_check=rho_check,hullcheck=chk,res=res),open('fam.json','w'))
# extremes
allr=[(name,)+tuple(r) for name,rows in res.items() for r in rows]
for blk,idx in (("A",2),("B",3)):
    s=sorted(allr,key=lambda r:abs(r[idx]),reverse=True)[:5]
    for r in s: print("extreme",blk,r[0],r[1],"%.4f"%r[idx],factorint(r[1]))
