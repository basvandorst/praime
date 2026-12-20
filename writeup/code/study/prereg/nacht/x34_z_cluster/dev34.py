import sys,math,os
from ana34 import *
CAL=[1048576,1482880,2097152,2965824,4194304,5931648,8388608,11863296,16777216]
FR=[130000000,150000000,170000000,220000000,240000000,280000000,460000000]
def r2310(x,d):
    rows,g=ana29.perbin(x,X29+f'{d}/e{x}.txt',X29+f'{d}/l{x}.txt',X29+f'{d}/hl{x}.txt')
    out=[]
    for a,b in BANDS+[(0,32)]:
        q=ana29.agg(rows,a,b)
        out.append((q['cnl']-hl_c(2310,a,b),q['ct4'],q['craw']))
    return out
pts=[]
for x in CAL:
    o=r2310(x,'cal');pts.append((math.log(x),o[4][0],o[4][1],[v[0] for v in o[:4]]))
    print(x,'r_tot %.3f (T4 se %.3f) bands'%(o[4][0],o[4][1]),[round(v[0],2) for v in o[:4]],'craw %.3f'%o[4][2])
for x in FR:
    if not os.path.exists(X29+f'fresh/e{x}.txt'):continue
    o=r2310(x,'fresh');pts.append((math.log(x),o[4][0],o[4][1],[v[0] for v in o[:4]]))
    print(x,'r_tot %.3f (T4 se %.3f) bands'%(o[4][0],o[4][1]),[round(v[0],2) for v in o[:4]],'craw %.3f'%o[4][2])
def fit(g):
    xs=[g(p[0]) for p in pts];ys=[p[1] for p in pts];n=len(xs)
    mx=sum(xs)/n;my=sum(ys)/n
    b=sum((a-mx)*(c-my) for a,c in zip(xs,ys))/sum((a-mx)**2 for a in xs);a0=my-b*mx
    rms=math.sqrt(sum((c-a0-b*a)**2 for a,c in zip(xs,ys))/(n-2))
    return a0,b,rms
for nm,g in (('r = A + B ln x',lambda L:L),('r = A + B/ln x',lambda L:1/L),('r = A + B/ln^2 x',lambda L:1/L**2)):
    a0,b,rms=fit(g)
    print(nm,'A %.3f B %.3f rms %.3f'%(a0,b,rms),' pred at x=2^15,2^16,2^17,2^18,2^19: ',' '.join('%.3f'%(a0+b*g(math.log(2.0**k))) for k in (15,16,17,18,19)),' at 3.4e7: %.3f'%(a0+b*g(math.log(3.4e7))),' at 1e12: %.3f'%(a0+b*g(math.log(1e12))))
