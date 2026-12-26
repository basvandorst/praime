import numpy as np, math, json
from sympy import divisors
exec(open('fam.py').read().split('# ---- families')[0])   # rho, Vblock, hullV helpers (recomputes rho table)
d=json.load(open('fam.json'))
def hull_full_count(Y,xlo,xhi):
    z=int(Y**0.36); A=math.isqrt(Y)
    a=np.arange(z+1,A+1,dtype=np.int64); b=(Y//a)+1; hull=[]
    for p in zip(a.tolist(),b.tolist()):
        while len(hull)>=2:
            o,q=hull[-2],hull[-1]
            if (q[0]-o[0])*(p[1]-o[1])-(q[1]-o[1])*(p[0]-o[0])<=0: hull.pop()
            else: break
        hull.append(p)
    hx=np.array([h[0] for h in hull]); return int(((hx>xlo)&(hx<=xhi)).sum())
out=[]
for name in ('F1_random','F5_smooth','F8_primes'):
    for (Y,dA,dB) in d['res'][name][:60]:
        A=math.isqrt(Y); xlo,xhi=A//2,A; mu=CP*Y**(1/3)*math.log(2)
        V3,R,n=Vblock(Y,xlo,xhi); Vt=hull_full_count(Y,xlo,xhi)
        nd=sum(1 for x in divisors(Y) if xlo<x<=xhi)
        out.append(dict(fam=name,Y=Y,V3=V3,Vtrue=Vt,sumrho=R,nd=nd,mu=mu,Dtrue=(Vt-R)/mu,D3=(V3-R)/mu))
json.dump(out,open('truecmp.json','w'))
for name in ('F1_random','F5_smooth','F8_primes'):
    r=[o for o in out if o['fam']==name]; Dt=np.array([o['Dtrue'] for o in r]); D3=np.array([o['D3'] for o in r]); bias=np.array([o['V3']-o['Vtrue'] for o in r]); nd=np.array([o['nd'] for o in r])
    print(name,"n",len(r),"Dtrue mean %.4f sd %.4f min %.4f max %.4f | D3 mean %.4f | bias V3-Vtrue mean %.1f sd %.1f | divisors mean %.1f"%(Dt.mean(),Dt.std(),Dt.min(),Dt.max(),D3.mean(),bias.mean(),bias.std(),nd.mean()))
allr=out; x=np.array([o['nd'] for o in allr]); y=np.array([o['Vtrue']-o['sumrho'] for o in allr]); yb=np.array([o['V3']-o['Vtrue'] for o in allr])
print("true: slope per divisor %.3f corr %.3f"%tuple(np.polyfit(x,y,1)[:1].tolist()+[np.corrcoef(x,y)[0,1]]))
print("bias: slope per divisor %.3f corr %.3f"%tuple(np.polyfit(x,yb,1)[:1].tolist()+[np.corrcoef(x,yb)[0,1]]))
