import math,sys,os
from verdict2a import load
def one(x,z0,D):
    P=load(f'{D}/bpin_{x}_{z0}.txt')[0];T=load(f'{D}/btr_{x}_{z0}.txt');n=len(T)
    q=lambda t:t['E2'][4]-2*t['LE'][4]+t['L2'][4]
    v=[q(t) for t in T];m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1));p=q(P)
    l=[t['L2'][4] for t in T];ml=sum(l)/n
    return dict(x=x,z0=z0,u=math.log(x)/math.log(z0),ratio=p/m,z=(p-m)/sd,rank=sum(1 for a in v if a<p),n=n,lratio=P['L2'][4]/ml)
if __name__=='__main__':
    f=open('verdict_x35_4.txt','w')
    class Tee:
        def write(self,s):sys.stdout.write(s);f.write(s)
    out=Tee()
    cases=[(1048576,z0,'c4') for z0 in (23,29,37,41,43,53,59)]+[(4194304,z0,'c4') for z0 in (37,61,71,83)]+[(4194304,47,'c2')]
    R=[one(*c) for c in cases]
    R.sort(key=lambda r:-r['u'])
    for r in R:
        print('x=2^%d z0=%-3d u=%.2f  sum Q_2^2 pinned/mean %.3f  z %+.2f  rank %d of %d  | sum L_2^2 pinned/mean %.3f'%(round(math.log2(r['x'])),r['z0'],r['u'],r['ratio'],r['z'],r['rank'],r['n'],r['lratio']),file=out)
    A=[r for r in R if 3.55<=r['u']<=4.15]
    ok=[r for r in A if r['rank']<=0.05*r['n'] and 0.80<=r['ratio']<=0.97]
    print('P4a: %d of %d cases with 3.55 <= u <= 4.15 have the pinned sieve in the lowest 5 percent of its translates and ratio in [0.80, 0.97] -> %s'%(len(ok),len(A),'PASS' if len(ok)>=len(A)-1 else 'FAIL'),file=out)
    B=[r for r in R if r['u']>4.15]
    okb=[r for r in B if 0.85<=r['ratio']<=1.05]
    print('P4b: %d of %d cases with u > 4.15 have ratio in [0.85, 1.05] -> %s'%(len(okb),len(B),'PASS' if len(okb)==len(B) else 'FAIL'),file=out)
