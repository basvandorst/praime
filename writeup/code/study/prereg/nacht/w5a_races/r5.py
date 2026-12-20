import json, cmath, math, random
from fractions import Fraction
from chars import Lzeros
from predict import model
random.seed(1)
res={}
import sys
for M in map(int,sys.argv[1:]):
    D,G,ix,mul,ords,chars,val,out=Lzeros(M); g=len(G)
    r2=[0]*g
    for i in range(g): r2[mul[i][i]]+=1
    zs=[]
    for ch,al in out:
        if all(x==0 for x in ch): continue
        for a in al:
            if abs(abs(a)-2**.5)<1e-8: zs.append((ch,a/2**.5))
    def lim(n,i):
        s=0
        for ch,b in zs: s-=(cmath.exp(-2j*math.pi*val(ch,i))*b**n).real/g
        if n%2==0: s-=r2[i]/g
        return s
    tors=all(any(abs((b**k)-1)<1e-9 for k in range(1,241)) for _,b in zs)
    P=1
    if tors:
        for _,b in zs:
            k=next(k for k in range(1,241) if abs(b**k-1)<1e-9); P=P*k//math.gcd(P,k)
        P=P*2//math.gcd(P,2)
    pairs={}
    for i in range(g):
        for j in range(i+1,g):
            if tors:
                vals=[lim(n,i)-lim(n,j) for n in range(P,2*P)]
                pos=sum(v>1e-9 for v in vals); neg=sum(v<-1e-9 for v in vals); tie=P-pos-neg
                ex=(pos,tie,neg,P)
            else: ex=None
            ups={}
            for ch,b in zs:
                c=-(cmath.exp(-2j*math.pi*val(ch,i))-cmath.exp(-2j*math.pi*val(ch,j)))/g
                key=round(cmath.phase(b),9)
                ups[key]=ups.get(key,0)+c
            free=[(k,c) for k,c in ups.items()]
            K=20000; cnt=0
            for t in range(K):
                par=t%2
                s=0
                done={}
                for k,c in free:
                    kk=round(abs(k),9)
                    if kk not in done: done[kk]=random.random()*2*math.pi
                    th=done[kk] if k>=0 else -done[kk]
                    s+=(c*cmath.exp(1j*th)).real
                if par==0: s-=(r2[i]-r2[j])/g
                cnt+=s>0
            pairs['%d-%d'%(G[i],G[j])]={'exact':ex,'LI':cnt/K}
    res[M]={'torsion':tors,'period':P,'pairs':pairs}
    print(M,'torsion',tors,'period',P)
    for k,v in pairs.items(): print('  ',k,v)
json.dump(res,open('R5_densities.json','w'))
