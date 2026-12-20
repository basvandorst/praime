import sys,math
from ana34 import *
XS=[1048576,1482880,2097152,2965824,4194304,5931648,8388608]
FINE=[(4*i,4*i+4) for i in range(8)]
def wavg1mt(a,b):
    t1=a/32;t2=b/32
    return (2/3)*((1-t1)**3-(1-t2)**3)/((1-t1)**2-(1-t2)**2)
acc=[[] for _ in FINE]
for x in XS:
    o=analyse(x,f'trd/t{x}.txt',X29+f'cal/e{x}.txt',X29+f'cal/l{x}.txt',X29+f'cal/hl{x}.txt',FINE)
    for i,r in enumerate(o):acc[i].append((r[2310]['r'],r[2310]['K'],r['craw'],math.log(x)))
print('band theta  r(2310) +- se   r/(1-th)   K_first   c_raw')
for i,(a,b) in enumerate(FINE):
    v=[t[0] for t in acc[i]];m=sum(v)/len(v);s=math.sqrt(sum((q-m)**2 for q in v)/(len(v)-1)/len(v))
    k=sum(t[1] for t in acc[i])/len(v);c=sum(t[2] for t in acc[i])/len(v)
    w=wavg1mt(a,b)
    print('%d %.3f-%.3f  %+.3f +- %.3f   %+.3f +- %.3f  %.3f  %.3f'%(i,a/32,b/32,m,s,m/w,s/w,k,c))
