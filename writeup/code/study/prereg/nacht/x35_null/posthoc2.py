import math,sys,os
from verdict2a import load,primes_to
def one(x,z0,out,D='c2'):
    fp=f'{D}/bpin_{x}_{z0}.txt';ft=f'{D}/btr_{x}_{z0}.txt'
    if not os.path.exists(ft):return None
    P=load(fp)[0];T=load(ft);n=len(T)
    if n<50:return None
    w0=2.0
    for p in primes_to(z0):w0*=p/(p-1)
    q2=(w0/math.log(x))**2
    De=sum(t['diag'] for t in T)/n
    def st(f):
        v=sorted(f(t) for t in T);m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1));p=f(P)
        rank=sum(1 for a in v if a<p)
        return m,sd,p,rank,v[n//2]
    mG,sG,pG,rG,medG=st(lambda t:t['E2'][4]-t['L2'][4])
    mL,sL,pL,rL,medL=st(lambda t:t['L2'][4])
    mE,sE,pE,rE,medE=st(lambda t:t['E2'][4])
    mQ,sQ,pQ,rQ,medQ=st(lambda t:t['E2'][4]-2*t['LE'][4]+t['L2'][4])
    mX,sX,pX,rX,medX=st(lambda t:2*(t['LE'][4]-t['L2'][4]))
    print('x=2^%d z0=%-3d u=%.2f | bilinear G = sum E^2 - sum L_2^2: pinned/mean %.3f, pinned/median %.3f, z %+.2f, rank %d of %d (translate sd/mean %.3f) | linear sum L_2^2: pinned/mean %.3f, pinned/median %.3f, rank %d | sum E^2: pinned/mean %.3f rank %d | mean G = %.4f percent of D_z0; G diluted (q^2 = %.3f) = %.4f percent of D_hyb'%(round(math.log2(x)),z0,math.log(x)/math.log(z0),pG/mG,pG/medG,(pG-mG)/sG,rG,n,sG/mG,pL/mL,pL/medL,rL,pE/mE,rE,100*mG/De,q2,100*q2*mG/De),file=out)
    print('        sum Q_2^2 = sum (E - L_2)^2: pinned/mean %.3f, z %+.2f, rank %d of %d (sd/mean %.3f); in percent of D_hyb: pinned - mean = %+.4f (eps_Q2 = %+.4f), translate sd %.4f | cross 2 sum L_2 Q_2: pinned %+.4f, translate mean %+.4f sd %.4f percent of D_hyb'%(pQ/mQ,(pQ-mQ)/sQ,rQ,n,sQ/mQ,100*q2*(pQ-mQ)/De,-100*q2*(pQ-mQ)/De,100*q2*sQ/De,100*q2*pX/De,100*q2*mX/De,100*q2*sX/De),file=out)
    return pG/mG,(pG-mG)/sG,rG,n
if __name__=='__main__':
    f=open('posthoc_x35_2.txt','w')
    class Tee:
        def write(self,s):sys.stdout.write(s);f.write(s)
    tee=Tee()
    for x,zs in ((262144,(13,19,31,47,61,101)),(1048576,(13,19,31,47,61,101)),(4194304,(13,31,47,101))):
        for z0 in zs:one(x,z0,tee)
