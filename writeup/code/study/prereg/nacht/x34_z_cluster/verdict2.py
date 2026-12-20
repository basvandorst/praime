import math,os
from ana34 import *
SMALL=[32768,46340,65536,92682,131072,185364,262144,370728]
MID=[24000000,34000000,48000000]
WB=[0.9389,0.7995,0.6159,0.3333]
MODELS={'lin':lambda L:0.409-0.068*L,'inv':lambda L:-1.867+18.844/L,'inv2':lambda L:-1.302+154.512/L**2}
out=[]
def P(s):
    print(s);out.append(s)
def robs(x,W,exact,ef,lf,hf,tf):
    rows,g=ana29.perbin(x,ef,lf,hf,exact)
    t=rdtr(tf) if tf else None
    res=[]
    for a,b in BANDS+[(0,32)]:
        q=ana29.agg(rows,a,b)
        if t:
            w1=sum(t['bin'][i][1] for i in range(a,b))
            L2=sum(t['l'][W][i][0] for i in range(a,b));LE=sum(t['l'][W][i][1] for i in range(a,b))
            res.append(q['craw']-L2/w1-2*(LE-L2)/w1-hl_c(W,a,b))
        else:
            res.append(q['cnl']-hl_c(2310,a,b))
    return res,agg_c(rows)
def agg_c(rows):
    return ana29.agg(rows,0,32)['craw']
d={k:[] for k in MODELS};rs=[];rb=[[],[],[],[]]
for x in SMALL:
    if x in (131072,262144):ef,lf,hf=X29+f'cal/e{x}.txt',X29+f'cal/l{x}.txt',X29+f'cal/hlex{x}.txt'
    else:ef,lf,hf=f'c2/e{x}.txt',f'c2/l{x}.txt',f'c2/hl{x}.txt'
    r,c=robs(x,210,True,ef,lf,hf,f'c2/t{x}.txt')
    r30,_=robs(x,30,True,ef,lf,hf,f'c2/t{x}.txt')
    L=math.log(x);rs.append(r[4])
    for i in range(4):rb[i].append(r[i])
    for k,f in MODELS.items():d[k].append(r[4]-f(L))
    P('x=%d ln x %.2f c_raw %.3f r(210) tot %+.3f bands %s | r(30) %+.3f | model lin %+.3f inv %+.3f inv2 %+.3f'%(x,L,c,r[4],' '.join('%+.2f'%v for v in r[:4]),r30[4],MODELS['lin'](L),MODELS['inv'](L),MODELS['inv2'](L)))
n=len(SMALL)
mean={k:sum(v)/n for k,v in d.items()};sse={k:sum(a*a for a in v) for k,v in d.items()}
P('small x: mean(obs - model): '+' '.join('%s %+.3f'%(k,mean[k]) for k in MODELS)+' | SSE: '+' '.join('%s %.4f'%(k,sse[k]) for k in MODELS))
p2a=abs(mean['inv'])<=0.07 and sse['inv']==min(sse.values())
P('P2a (|mean obs - inv| <= 0.07 and inv has the smallest SSE): '+('PASS' if p2a else 'FAIL'))
mr=[]
for x in MID:
    r,c=robs(x,2310,False,f'c2/e{x}.txt',f'c2/l{x}.txt',f'c2/hl{x}.txt',None)
    mr.append(r[4]);P('x=%d ln x %.2f c_raw %.3f r(2310) tot %+.3f bands %s'%(x,math.log(x),c,r[4],' '.join('%+.2f'%v for v in r[:4])))
mm=sum(mr)/len(mr);p2b=-0.90<=mm<=-0.66
P('P2b mean r over the three intermediate x = %+.3f, window [-0.90, -0.66]: %s'%(mm,'PASS' if p2b else 'FAIL'))
a_tot=-(sum(rs)/n)/(2/3);ab=[-(sum(rb[i])/n)/WB[i] for i in range(4)]
p2c=all(abs(v-a_tot)<=0.25 for v in ab)
P('P2c shape, small x pooled: a_tot %.3f, band a = %s (each within 0.25 of a_tot): %s'%(a_tot,' '.join('%.3f'%v for v in ab),'PASS' if p2c else 'FAIL'))
P('OVERALL '+('PASS' if p2a and p2b and p2c else 'FAIL'))
open('verdict_x34_2.txt','w').write('\n'.join(out)+'\n')
