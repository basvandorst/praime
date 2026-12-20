import math,os,sys
from verdict5 import load
from verdict2a import primes_to
def diag(f):
    return [float(l.split()[2]) for l in open(f)]
out=open('posthoc_x35_5.txt','w')
def pr(s):
    print(s);out.write(s+'\n')
pr('origin deficit of the bilinear energy of the unthinned pinned sieve, eps_origin = -100 (Q_pinned - mean Q_translates)/D_z0, D_z0 = mean realised diagonal of the translates')
pr('x     z0   u     q^2    | W=2: Q/D pct, eps_origin, (sd) | W=210: Q/D pct, eps_origin (sd) | W=2310: Q/D pct, eps_origin (sd), ratio | diluted by q^2 (hybrid A units): eps at W=2310')
for x,zs in ((262144,(19,31,47,61,101)),(1048576,(31,41,47,61,101)),(4194304,(47,71))):
    for z0 in zs:
        ft=f'c5/wtr_{x}_{z0}.txt';fp=f'c5/wpin_{x}_{z0}.txt'
        if not os.path.exists(ft) or not os.path.exists(fp):continue
        T=load(ft);n=len(T)
        if n<20:continue
        P=load(fp)[0];D=sum(diag(ft))/n
        w0=2.0
        for p in primes_to(z0):w0*=p/(p-1)
        q2=(w0/math.log(x))**2
        s='2^%d  %-4d %.2f  %.3f '%(round(math.log2(x)),z0,math.log(x)/math.log(z0),q2)
        for W in (2,210,2310):
            v=[t[W][1] for t in T];m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1))
            s+=' | %7.3f %+7.3f (%.3f)'%(100*m/D,-100*(P[W][1]-m)/D,100*sd/D)
            if W==2310:s+=' %.3f | %+.4f'%(P[W][1]/m,-100*q2*(P[W][1]-m)/D)
        pr(s)
