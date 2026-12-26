import numpy as np, math, json
from sympy import divisors
d=json.load(open('fam.json')); res=d['res']
# (1) full-band hull restricted to block vs three-term count
def hull_full(Y):
    z=int(Y**0.36); A=math.isqrt(Y)
    a=np.arange(z+1,A+1,dtype=np.int64); b=(Y//a)+1; hull=[]
    for p in zip(a.tolist(),b.tolist()):
        while len(hull)>=2:
            o,q=hull[-2],hull[-1]
            if (q[0]-o[0])*(p[1]-o[1])-(q[1]-o[1])*(p[0]-o[0])<=0: hull.pop()
            else: break
        hull.append(p)
    return np.array([h[0] for h in hull])
out=[]
for (Y,xlo,xhi,V3,Vh) in d['hullcheck']:
    hx=hull_full(Y); n=int(((hx>xlo)&(hx<=xhi)).sum()); out.append((Y,xlo,xhi,V3,Vh,n))
print("fullhull (Y,xlo,xhi,V3,Vblockhull,Vfullhull_in_block):",out)
# (2) divisor regression: D*mu vs number of divisors of Y in each block
CP=0.6925430942; rows=[]
for name,rr in res.items():
    for (Y,dA,dB) in rr:
        mu=CP*Y**(1/3)*math.log(2); A=math.isqrt(Y); XB=int(Y**0.46)
        dv=divisors(Y); nA=sum(1 for x in dv if A//2<x<=A); nB=sum(1 for x in dv if XB<x<=2*XB)
        rows.append((name,Y,dA*mu,dB*mu,nA,nB,len(dv)))
arr=np.array([[r[2],r[3],r[4],r[5],r[6]] for r in rows])
for blk,(i,j) in (("A",(0,2)),("B",(1,3))):
    x=arr[:,j]; y=arr[:,i]; sl,ic=np.polyfit(x,y,1); c=np.corrcoef(x,y)[0,1]
    print(blk,"slope per divisor %.3f intercept %.2f corr %.3f; divisors in block: mean %.2f max %d"%(sl,ic,c,x.mean(),x.max()))
    # within random only
    m=np.array([r[0]=='F1_random' for r in rows]); print(blk,"random only: mean(V-sum rho) %.2f, mean divisors %.2f"%(y[m].mean(),x[m].mean()))
    m=np.array([r[0]=='F5_smooth' for r in rows]); print(blk,"smooth only: mean(V-sum rho) %.2f, mean divisors %.2f; residual after slope: %.2f"%(y[m].mean(),x[m].mean(),(y[m]-sl*x[m]-ic).mean()))
json.dump(dict(fullhull=out,rows=rows),open('div.json','w'))
