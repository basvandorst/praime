import sys,math,os
from ana34 import *
SMALL=[32768,46340,65536,92682,131072,185364,262144,370728]
CAL=[1048576,1482880,2097152,2965824,4194304,5931648,8388608,11863296,16777216]
MID=[24000000,34000000,48000000]
FR=[130000000,150000000,170000000,220000000,240000000,280000000,460000000]
def rr(x,ef,lf,hf,exact,W):
    rows,g=ana29.perbin(x,ef,lf,hf,exact)
    f=g['D']/g['Dt'];res={}
    for nm,(a,b) in zip(('B1','B2','B3','B4','tot'),BANDS+[(0,32)]):
        q=ana29.agg(rows,a,b)
        h=hl_c(W,a,b)
        res[nm]=(q['cnl']-h,(f*(q['E2']-q['d']-q['v'])-q['t3']-q['t4'])/q['w1']-h)
    return res,f
pts=[]
for x in SMALL:
    if x in (131072,262144):ef,lf,hf=X29+f'cal/e{x}.txt',X29+f'cal/l{x}.txt',X29+f'cal/hlex{x}.txt'
    else:ef,lf,hf=f'c2/e{x}.txt',f'c2/l{x}.txt',f'c2/hl{x}.txt'
    pts.append((x,'small')+rr(x,ef,lf,hf,True,2310))
for x in CAL:pts.append((x,'cal')+rr(x,X29+f'cal/e{x}.txt',X29+f'cal/l{x}.txt',X29+f'cal/hl{x}.txt',False,2310))
for x in MID:pts.append((x,'mid')+rr(x,f'c2/e{x}.txt',f'c2/l{x}.txt',f'c2/hl{x}.txt',False,2310))
for x in FR:pts.append((x,'large')+rr(x,X29+f'fresh/e{x}.txt',X29+f'fresh/l{x}.txt',X29+f'fresh/hl{x}.txt',False,2310))
print('x set  D/Dt-1   r_tot(x29 conv)  r_tot(absolute)   bands absolute')
for x,s,res,f in pts:
    print('%10d %-5s %+.5f  %+.3f  %+.3f   %s'%(x,s,f-1,res['tot'][0],res['tot'][1],' '.join('%+.2f'%res[b][1] for b in ('B1','B2','B3','B4'))))
def fit(sel,k,g,key='tot'):
    P=[(g(math.log(x)),res[key][k]) for x,s,res,f in pts if s in sel]
    n=len(P);mx=sum(a for a,_ in P)/n;my=sum(b for _,b in P)/n
    sxx=sum((a-mx)**2 for a,_ in P)
    B=sum((a-mx)*(b-my) for a,b in P)/sxx;A=my-B*mx
    rms=math.sqrt(sum((b-A-B*a)**2 for a,b in P)/(n-2))
    return A,B,rms,rms/math.sqrt(sxx)
ALL=('small','cal','mid','large')
for k,nm in ((0,'x29 convention'),(1,'absolute')):
    for fn,g in (('A + B ln x',lambda L:L),('A + B/ln x',lambda L:1/L),('A + B/ln^2 x',lambda L:1/L**2)):
        A,B,rms,se=fit(ALL,k,g)
        A2,B2,rms2,se2=fit(('cal','mid','large'),k,g)
        print('%-14s r_tot = %-13s all 27 x: A %+.3f B %+.3f (se %.3f) rms %.3f | x >= 2^20 (19 x): A %+.3f B %+.3f rms %.3f'%(nm,fn,A,B,se,rms,A2,B2,rms2))
for k,nm in ((0,'x29 convention'),(1,'absolute')):
    print(nm,'band slopes per ln x (all 27 x), and slope / band mean of (1-theta):',' '.join('%s %+.4f (%.3f)'%(b,fit(ALL,k,lambda L:L,b)[1],-fit(ALL,k,lambda L:L,b)[1]/w) for b,w in zip(('B1','B2','B3','B4'),(0.9389,0.7995,0.6159,0.3333))))
    print(nm,'band slopes x >= 2^20 only:',' '.join('%s %+.4f (%.3f)'%(b,fit(('cal','mid','large'),k,lambda L:L,b)[1],-fit(('cal','mid','large'),k,lambda L:L,b)[1]/w) for b,w in zip(('B1','B2','B3','B4'),(0.9389,0.7995,0.6159,0.3333))))
