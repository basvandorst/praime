import math,sys
from verdict5 import load
from verdict2a import primes_to
out=open('verdict_x35_7b.txt','w')
def pr(s):
    print(s);out.write(s+'\n')
ok=[]
for x,zs in ((262144,(61,101,151,211,307,509)),(1048576,(101,211,509,1021))):
    for z0 in zs:
        ft=f'c7b/wtr_{x}_{z0}.txt';T=load(ft);n=len(T);P=load(f'c7b/wpin_{x}_{z0}.txt')[0]
        D=sum(float(l.split()[2]) for l in open(ft))/n
        s='x=2^%d z0=%-3d u=%.2f n=%d'%(round(math.log2(x)),z0,math.log(x)/math.log(z0),n)
        for W in (2,210,2310):
            v=[t[W][1] for t in T];m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1));p=P[W][1];rank=sum(1 for a in v if a<p)
            l=[t[W][0] for t in T];ml=sum(l)/n
            s+=' | W=%d: Q/D %.3f pct, pinned/mean %.3f, rank %d, eps_origin %+.3f (sd %.3f) pct of D, L pinned/mean %.1f'%(W,100*m/D,p/m,rank,-100*(p-m)/D,100*sd/D,P[W][0]/ml)
            if W==2310 and z0 in (61,101,151,211):ok.append(rank==0 and 0.80<=p/m<=0.95)
        pr(s)
pr('P7b (z0 = 61 .. 211, self-normalised: rank 0 and pinned/mean in [0.80, 0.95] at W = 2310): %d of %d -> %s'%(sum(ok),len(ok),'PASS' if all(ok) else 'FAIL'))
