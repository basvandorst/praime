import math,os
XS=(1048576,4194304);CS=('0.34','0.37','0.40','0.45','0.48')
REFP=(1.0,0.85,0.66,0.36)
def load(x,c):
    fn='d3_%d_%s.txt'%(x,c)
    if not os.path.exists(fn): return None
    T=None;P=[];info=''
    for l in open(fn):
        a=l.split()
        if a[0]=='INFO': info=l.strip()
        elif a[0]=='TRUE': T=[float(v) for v in a[2:]]
        elif a[0]=='PERM': P.append([float(v) for v in a[2:]])
    return info,T,P
def st(T,P,i):
    n=len(P);m=sum(p[i] for p in P)/n;sd=math.sqrt(sum((p[i]-m)**2 for p in P)/(n-1))
    return T[i],m,sd,((T[i]-m)/sd if sd>0 else float("nan")),T[i]-m,n
R={}
for x in XS:
    for c in CS:
        d=load(x,c)
        if d is None or d[1] is None or len(d[2])<20: print('x %d c %s: not run or incomplete'%(x,c));continue
        info,T,P=d;R[(x,c)]=(T,P)
        tot=st(T,P,0);cl=st(T,P,7)
        print(info)
        print('  all even lags : kappa_g %.4f  null %.4f +- %.4f (n %d)  z %+.2f | bands true-null: %s | band z: %s'%(tot[0],tot[1],tot[2],tot[5],tot[3],' '.join('%+.4f'%st(T,P,i)[4] for i in (1,2,3,4)),' '.join('%+.1f'%st(T,P,i)[3] for i in (1,2,3,4))))
        print('  clean lags    : kappa_g %.4f  null %.4f +- %.4f  z %+.2f | bands true-null: %s | band z: %s | share of the Poisson value %.3f'%(cl[0],cl[1],cl[2],cl[3],' '.join('%+.4f'%st(T,P,i)[4] for i in (8,9,10,11)),' '.join('%+.1f'%st(T,P,i)[3] for i in (8,9,10,11)),T[12]/T[6]))
def verdict(i0,name):
    res=[]
    for x in XS:
        if any((x,c) not in R for c in CS): res.append('INCOMPLETE');continue
        z={c:st(R[(x,c)][0],R[(x,c)][1],i0)[3] for c in CS};d={c:st(R[(x,c)][0],R[(x,c)][1],i0)[4] for c in CS}
        if all(abs(z[c])<=2.58 for c in CS): v='FAIR EVERYWHERE'
        elif abs(z['0.34'])<=2.58 and z['0.48']<=-2.58 and d['0.48']<=d['0.40'] and d['0.45']<=d['0.37']: v='COIN (hypothesis holds)'
        else: v='OTHER ('+', '.join('c=%s: %s'%(c,'excess' if z[c]>=2.58 else 'deficit' if z[c]<=-2.58 else 'fair') for c in CS)+')'
        res.append(v)
        cm=max(CS,key=lambda c:abs(z[c]));T,P=R[(x,cm)]
        db=[st(T,P,i0+1+b)[4] for b in range(4)]
        prof=[db[b]/db[0] if db[0]!=0 else float('nan') for b in range(4)]
        ok=db[0]<0 and all(abs(prof[b]-REFP[b])<=0.25 for b in range(1,4))
        print('%s, x = %d: %s | profile at c = %s (largest |z|): true-null by band %s, relative to B1 %s -> %s'%(name,x,v,cm,' '.join('%+.4f'%v2 for v2 in db),' '.join('%.2f'%p for p in prof),'close to 1 - theta' if ok else 'not the 1 - theta deficit profile'))
    if res and all(r==res[0] for r in res): print('%s VERDICT: %s'%(name,res[0]))
    else: print('%s VERDICT: MIXED/INCOMPLETE %s'%(name,res))
verdict(0,'PRIMARY (all even lags)')
verdict(7,'SECONDARY (clean lags)')
