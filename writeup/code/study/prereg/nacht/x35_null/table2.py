import math,os
from verdict2a import load,primes_to
print('x     z0   u     q^2    eps_hyb (pct of D_hyb)  translate sd   bilinear energy sum (E-L_2)^2:      linear energy sum L_2^2:')
print('                         registered statistic                    pinned/mean   z      rank          pinned/mean')
for x,zs in ((262144,(13,19,31,47,61,101)),(1048576,(13,19,31,47,61,101)),(4194304,(13,31,47,101))):
    for z0 in zs:
        ft=f'c2/btr_{x}_{z0}.txt'
        if not os.path.exists(ft):continue
        T=load(ft);n=len(T);P=load(f'c2/bpin_{x}_{z0}.txt')[0]
        w0=2.0
        for p in primes_to(z0):w0*=p/(p-1)
        q2=(w0/math.log(x))**2;De=sum(t['diag'] for t in T)/n
        def st(f):
            v=[f(t) for t in T];m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1));p=f(P)
            return m,sd,p,sum(1 for a in v if a<p)
        mG,sG,pG,rG=st(lambda t:t['E2'][4]-t['L2'][4]);mQ,sQ,pQ,rQ=st(lambda t:t['E2'][4]-2*t['LE'][4]+t['L2'][4]);mL,sL,pL,rL=st(lambda t:t['L2'][4])
        u=math.log(x)/math.log(z0)
        print('2^%d  %-4d %.2f  %.3f  %+8.4f %s           %.4f         %.3f      %+6.2f  %3d of %d    %8.2f'%(round(math.log2(x)),z0,u,q2,-100*q2*(pG-mG)/De,'*' if u>=4 else ' ',100*q2*sG/De,pQ/mQ,(pQ-mQ)/sQ,rQ,n,pL/mL))
print('* = enters the registered verdict (u >= 4)')
