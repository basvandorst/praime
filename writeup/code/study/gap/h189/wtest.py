import numpy as np, math, json, sys
sys.path.insert(0,'.')
from mismatch import hull_vertices, model_a
def psi(u): return u-np.floor(u)-0.5
def model_counts(Y):
    A=math.isqrt(Y); xlo,xhi=A//2,A
    x=np.arange(xlo+1,xhi+1,dtype=np.int64); xf=x.astype(np.float64)
    g=Y/xf**3; r=(Y%(x*x)).astype(np.float64)/xf**2; yx=(Y%x)/xf
    # h188 style: single W from g.max()
    W1=int(1.145*g.max()**(-1/3))+2
    m=np.full(x.shape,np.inf)
    for k in range(1,W1+1):
        kb=k*r; m=np.minimum(m,k*k*g+np.abs(kb-np.round(kb)))
    a1=1-m; L1=(1-a1)+psi(yx)-psi(yx-a1)
    # per-x W
    a2,k2,W2=model_a(Y,x,'D'); L2=(1-a2)+psi(yx)-psi(yx-a2)
    z=int(Y**0.36); xs=np.arange(z+1,A+1,dtype=np.int64); Vb=hull_vertices(xs,Y//xs+1)
    ext=A+3*int(2*A**1.5/math.sqrt(Y))+5; xe=np.arange(z+1,ext+1,dtype=np.int64); Ve=hull_vertices(xe,Y//xe+1)
    tb=sum(1 for v in Vb if xlo<v<=xhi); te=sum(1 for v in Ve if xlo<v<=xhi)
    # where the two models differ
    d=np.where(np.abs(L1-L2)>0.5)[0]
    divs=int((Y%x==0).sum())
    return dict(Y=Y,W_single=W1,W_perx=(int(W2.min()),int(W2.max())),model_singleW=float(L1.sum()),model_perxW=float(L2.sum()),
                one_interval_perx=int((yx>=a2).sum()),true_band=tb,true_ext=te,n_differ=len(d),
                differ_frac_top_half=float((x[d]>(xlo+xhi)/2).mean()) if len(d) else None,
                kmin_at_differ_max=int(k2[d].max()) if len(d) else None, divisors_in_block=divs)
out=[]
for Y in [10**9, 10**9+7, 1008000000, 2*10**9, 1000000000+2**4*3**6*5**2]:
    o=model_counts(Y); out.append(o); print(o,flush=True)
json.dump(out,open('wtest.json','w'),indent=1)
