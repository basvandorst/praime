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
        r=q['cnl']-h
        res[nm]=(r,r*q['w1']/q['d'],q['w1']/q['d'],q['t4']/q['d'],r*q['w1']/q['t4'])
    return res
G=[]
for x in SMALL:
    if x in (131072,262144):G.append(('small',x,one(x,X29+f'cal/e{x}.txt',X29+f'cal/l{x}.txt',X29+f'cal/hlex{x}.txt',True)))
    else:G.append(('small',x,one(x,f'c2/e{x}.txt',f'c2/l{x}.txt',f'c2/hl{x}.txt',True)))
for x in CAL:G.append(('cal',x,one(x,X29+f'cal/e{x}.txt',X29+f'cal/l{x}.txt',X29+f'cal/hl{x}.txt',False)))
for x in MID:G.append(('mid',x,one(x,f'c2/e{x}.txt',f'c2/l{x}.txt',f'c2/hl{x}.txt',False)))
for x in FR:G.append(('large',x,one(x,X29+f'fresh/e{x}.txt',X29+f'fresh/l{x}.txt',X29+f'fresh/hl{x}.txt',False)))
print('x  r_tot  eps = -r W1/D (percent): tot B1 B2 B3 B4 | W1/D tot | T4/D tot | r W1/T4 tot')
for s,x,res in G:
    print('%10d %-5s %+.3f  %.3f  %s | %.5f | %+.4f | %+.4f'%(x,s,res['tot'][0],-100*res['tot'][1],' '.join('%.3f'%(-100*res[b][1]) for b in NM[:4]),res['tot'][2],res['tot'][3],res['tot'][4]))
for s in ('small','cal','mid','large'):
    sel=[res for ss,x,res in G if ss==s];n=len(sel)
    m=[-100*sum(r[b][1] for r in sel)/n for b in NM]
    sd=math.sqrt(sum((-100*r['tot'][1]-m[4])**2 for r in sel)/(n-1)/n)
    print('group %-5s eps percent: B1 %.3f B2 %.3f B3 %.3f B4 %.3f tot %.3f (se %.3f)'%(s,m[0],m[1],m[2],m[3],m[4],sd))
E=[(math.log(x),-100*res['tot'][1]) for s,x,res in G]
n=len(E);mx=sum(a for a,_ in E)/n;my=sum(b for _,b in E)/n;sxx=sum((a-mx)**2 for a,_ in E)
B=sum((a-mx)*(b-my) for a,b in E)/sxx
rms=math.sqrt(sum((b-my-B*(a-mx))**2 for a,b in E)/(n-2))
print('eps (percent) over all 27 x: mean %.3f, slope per ln x %+.4f (se %.4f), rms about the line %.3f, rms about the mean %.3f'%(my,B,rms/math.sqrt(sxx),rms,math.sqrt(sum((b-my)**2 for _,b in E)/(n-1))))
E2=[e for e in E if e[0]>13.8]
n=len(E2);mx=sum(a for a,_ in E2)/n;my=sum(b for _,b in E2)/n;sxx=sum((a-mx)**2 for a,_ in E2)
B=sum((a-mx)*(b-my) for a,b in E2)/sxx
rms=math.sqrt(sum((b-my-B*(a-mx))**2 for a,b in E2)/(n-2))
print('eps (percent) over the 19 x >= 2^20: mean %.3f, slope per ln x %+.4f (se %.4f), rms about the mean %.3f'%(my,B,rms/math.sqrt(sxx),math.sqrt(sum((b-my)**2 for _,b in E2)/(n-1))))
