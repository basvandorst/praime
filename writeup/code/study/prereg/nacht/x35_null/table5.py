import math,os,sys
from verdict5 import load
from verdict2a import primes_to
print('x     z0   u     n    | W = 2: ratio  rank  L-ratio | W = 210: ratio  rank | W = 2310: ratio  z      rank  L-ratio | Q_2310/D   deficit (pct of D)   translate sd')
for D_,cases in (('c5',((262144,(19,31,47,61,101)),(1048576,(31,41,47,61,101)),(4194304,(47,71)))),('c7',((262144,(151,211,307,509)),(1048576,(151,211))))):
    for x,zs in cases:
        for z0 in zs:
            ft=f'{D_}/wtr_{x}_{z0}.txt';fp=f'{D_}/wpin_{x}_{z0}.txt'
            if not os.path.exists(ft):continue
            T=load(ft);n=len(T)
            if n<20:continue
            P=load(fp)[0];D=sum(float(l.split()[2]) for l in open(ft))/n
            s='2^%d  %-4d %.2f  %-4d'%(round(math.log2(x)),z0,math.log(x)/math.log(z0),n)
            for W in (2,210,2310):
                v=[t[W][1] for t in T];m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1));p=P[W][1];rank=sum(1 for a in v if a<p)
                ml=sum(t[W][0] for t in T)/n
                if W==2:s+=' | %6.3f  %3d  %7.1f'%(p/m,rank,P[W][0]/ml)
                elif W==210:s+=' | %6.3f  %3d'%(p/m,rank)
                else:s+=' | %6.3f  %+6.2f  %3d  %7.1f | %6.3f    %+7.3f              %.3f'%(p/m,(p-m)/sd,rank,P[W][0]/ml,100*m/D,-100*(p-m)/D,100*sd/D)
            print(s+('   (cycle 7)' if D_=='c7' else ''))
