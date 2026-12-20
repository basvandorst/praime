import sys,math
rows=[l.split() for l in open(sys.argv[1]) if l.strip()]
K=len(rows); n=27
h=[int(r[0]) for r in rows]; v=[list(map(int,r[1:])) for r in rows]
out=[]
def tl1(n): return 2**(-n/4)+3*math.sqrt(2/K)
for nn,ci,si in ((27,0,1),(28,2,3)):
    R=sum(x[ci]**2 for x in v)/sum(2*x[si] for x in v)
    z=[x[ci]/math.sqrt(2*x[si]) for x in v]
    m2=sum(a*a for a in z)/K; m4=sum(a**4 for a in z)/K; k=m4/m2**2
    out.append((f'V1s n={nn}',R,1,tl1(nn),abs(R-1)<=tl1(nn)))
    tk=2**(-(nn-8)/4)+3*math.sqrt(24/K)
    out.append((f'V2s n={nn}',k,3,tk,abs(k-3)<=tk))
    b=math.sqrt(2*math.log(K))+1; mx=max(abs(a) for a in z)
    out.append((f'M1s n={nn}',mx,b,0,mx<=b))
def vt(x): return min((x&-x).bit_length()-1,2)
pred={0:0.0,1:1/math.sqrt(3),2:math.sqrt(2)/3}
for c in (0,1,2):
    xs=[];ys=[]
    for hh,x in zip(h,v):
        if vt(hh)!=c: continue
        xs.append(x[0]/math.sqrt(2*x[1])); ys.append(x[4]/math.sqrt(2*x[5]))
    r=sum(a*b for a,b in zip(xs,ys))/math.sqrt(sum(a*a for a in xs)*sum(b*b for b in ys))
    t=2*2**(-27/4)*pred[c]+3*math.sqrt(2/len(xs))
    out.append((f'Xs Q=t v={c} K={len(xs)}',r,pred[c],t,abs(r-pred[c])<=t))
for o in out: print(f'{o[0]:22s} obs={o[1]:.5f} pred={o[2]:.5f} tol={o[3]:.5f} {"PASS" if o[4] else "FAIL"}')
print('total',len(out),'pass',sum(o[4] for o in out))
