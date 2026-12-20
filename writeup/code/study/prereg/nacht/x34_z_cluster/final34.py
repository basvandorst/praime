import math
from ana34 import *
SMALL=[32768,46340,65536,92682,131072,185364,262144,370728]
CAL=[1048576,1482880,2097152,2965824,4194304,5931648,8388608,11863296,16777216]
MID=[24000000,34000000,48000000]
FR=[130000000,150000000,170000000,220000000,240000000,280000000,460000000]
NM=('B1','B2','B3','B4','tot')
def one(x,ef,lf,hf,exact):
    rows,g=ana29.perbin(x,ef,lf,hf,exact)
    res={}
    for nm,(a,b) in zip(NM,BANDS+[(0,32)]):
        q=ana29.agg(rows,a,b);h=hl_c(2310,a,b)
        craw=(q['E2']-q['d']-q['t3']-q['t4'])/q['w1']
        res[nm]=(craw,craw-q['cnl']+h,q['cnl']-h)
    return res
G={}
def add(s,x,*a):G.setdefault(s,[]).append((x,one(x,*a)))
for x in SMALL:
    if x in (131072,262144):add('small',x,X29+f'cal/e{x}.txt',X29+f'cal/l{x}.txt',X29+f'cal/hlex{x}.txt',True)
    else:add('small',x,f'c2/e{x}.txt',f'c2/l{x}.txt',f'c2/hl{x}.txt',True)
for x in CAL:add('cal',x,X29+f'cal/e{x}.txt',X29+f'cal/l{x}.txt',X29+f'cal/hl{x}.txt',False)
for x in MID:add('mid',x,f'c2/e{x}.txt',f'c2/l{x}.txt',f'c2/hl{x}.txt',False)
for x in FR:add('large',x,X29+f'fresh/e{x}.txt',X29+f'fresh/l{x}.txt',X29+f'fresh/hl{x}.txt',False)
def fit(sel,nm):
    P=[(math.log(x),res[nm][2]) for s in sel for x,res in G[s]]
    n=len(P);mx=sum(a for a,_ in P)/n;my=sum(b for _,b in P)/n;sxx=sum((a-mx)**2 for a,_ in P)
    B=sum((a-mx)*(b-my) for a,b in P)/sxx;A=my-B*mx
    rms=math.sqrt(sum((b-A-B*a)**2 for a,b in P)/(n-2))
    return A,B,rms/math.sqrt(sxx),rms
DEV=('cal','large')
F={nm:fit(DEV,nm) for nm in NM}
print('fit on the 16 development x (2^20..2^24 and 1.3e8..4.6e8), r(2310) = A + B ln x:')
for nm in NM:print('  %s A %+.3f B %+.4f (se %.4f) rms %.3f'%((nm,)+F[nm]))
KD={nm:sum(res[nm][1] for s in DEV for x,res in G[s])/16 for nm in NM}
print('K_first(2310) mean over the 16 development x:',' '.join('%s %.3f'%(nm,KD[nm]) for nm in NM))
for s in ('small','cal','mid','large'):
    n=len(G[s]);ml=sum(math.log(x) for x,_ in G[s])/n
    print('group %-5s n=%d mean ln x %.2f'%(s,n,ml))
    for k,lab in ((0,'c_raw measured'),(1,'K_first      '),(2,'r measured   ')):
        m=[sum(res[nm][k] for _,res in G[s])/n for nm in NM]
        sd=[math.sqrt(sum((res[nm][k]-mm)**2 for _,res in G[s])/(n-1)/n) for nm,mm in zip(NM,m)]
        print('   %s %s   (se %s)'%(lab,' '.join('%+.3f'%v for v in m),' '.join('%.3f'%v for v in sd)))
    pr=[F[nm][0]+F[nm][1]*ml for nm in NM]
    print('   r law         %s'%' '.join('%+.3f'%v for v in pr))
    print('   c law (K_dev + r law) %s'%' '.join('%+.3f'%(KD[nm]+v) for nm,v in zip(NM,pr)))
A,B=F['tot'][0],F['tot'][1]
for x in (1e10,1e12,1e15,1e20):print('extrapolation x=%.0e: r %.2f c %.2f'%(x,A+B*math.log(x),KD['tot']+A+B*math.log(x)))
print('c = 0 at ln x = %.1f'%(-(KD['tot']+A)/B))
