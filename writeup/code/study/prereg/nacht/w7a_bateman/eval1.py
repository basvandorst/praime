import json,math,re
P=json.load(open('predictions_1.json'))
def tol(p): return 3*math.sqrt(2*p)+0.004*p+2
def atol(p): return 3*math.sqrt(8*p)+0.01*p
def parse(path):
    rows=[]
    for l in open(path):
        if l.startswith('DONE'): continue
        p=l.split(); d={'id':p[0],'m':int(p[1])}
        for kv in p[2:]:
            k,v=kv.split('='); d[k]=int(v)
        rows.append(d)
    return rows
rep=[]
def say(s): print(s); rep.append(s)
R=parse('test1/R.txt')
exc=sum(r['exc'] for r in R); Ip=sum(r['Iplus'] for r in R)
bad2=0;miss4=0;agg={}
for r in R:
    p=P['R']['%s_%d'%(r['id'],r['m'])]
    if r['S']!=p['S'] or r['sum_mu']!=p['sum_mu']: bad2+=1
    if abs(r['I']-p['pred_I'])>tol(p['pred_I']): miss4+=1
    a=agg.setdefault(r['m'],[0,0,0]); a[0]+=r['I']; a[1]+=p['pred_I']; a[2]+=p['naive']
say('R: cells %d, R1 exceptions %d, R2 inexact cells %d, R3 irreducibles in + classes %d, R4 per-cell misses %d'%(len(R),exc,bad2,Ip,miss4))
aggok=True
for m in sorted(agg):
    I,pr,nv=agg[m]; ok=abs(I-pr)<=atol(pr); aggok&=ok
    say('  R4 m=%d  I=%d  pred=%.1f (ratio %.4f)  naive=%.1f (ratio %.4f) %s'%(m,I,pr,I/pr,nv,I/nv,'ok' if ok else 'MISS'))
say('R verdict: R1 %s R2 %s R3 %s R4 %s'%('PASS' if exc==0 else 'FAIL','PASS' if bad2==0 else 'FAIL','PASS' if Ip==0 else 'FAIL','PASS' if (miss4<=19 and aggok) else 'FAIL'))
forced=[r for r in R if abs(P['R']['%s_%d'%(r['id'],r['m'])]['kappa']-1)==1]
say('  forced cells: %d (kappa 0: %d with I total %d; kappa 2: %d)'%(len(forced),sum(1 for r in forced if P['R']['%s_%d'%(r['id'],r['m'])]['kappa']==0),sum(r['I'] for r in forced if P['R']['%s_%d'%(r['id'],r['m'])]['kappa']==0),sum(1 for r in forced if P['R']['%s_%d'%(r['id'],r['m'])]['kappa']==2)))
for key in ('B8','B12','B16'):
    B=parse('test1/%s.txt'%key); bad=0; agg={}
    for r in B:
        p=P[key]['%s_%d'%(r['id'],r['m'])]
        if r['S']!=p['S'] or r['sum_mu']!=p['sum_mu']: bad+=1
        if key=='B8':
            a=agg.setdefault(r['m'],[0,0,0]); a[0]+=r['I']; a[1]+=p['pred_I']; a[2]+=p['naive']
    say('%s: cells %d inexact %d, value exceptions %d, I in + classes %d'%(key,len(B),bad,sum(r['exc'] for r in B),sum(r['Iplus'] for r in B)))
    aggok=True
    for m in sorted(agg):
        I,pr,nv=agg[m]; ok=abs(I-pr)<=atol(pr); aggok&=ok
        say('  B8 m=%d I=%d pred=%.1f naive=%.1f %s'%(m,I,pr,nv,'ok' if ok else 'MISS'))
    if key=='B8':
        for r in B:
            if r['id']=='8': say('  CCG X^8+t^3 m=%d: S=%d sum_mu=%d I=%d'%(r['m'],r['S'],r['sum_mu'],r['I']))
    say('%s verdict %s'%(key,'PASS' if bad==0 and aggok else 'FAIL'))
C=parse('test1/C.txt'); bad=0
for r in C:
    e=P['C']['%s_%d'%(r['id'],r['m'])]['eps_forced']
    if e==0: ok=(r['plus']==r['minus'])
    elif e==1: ok=(r['minus']==0 and r['I']==0)
    else: ok=(r['plus']==0)
    if not ok: bad+=1; say('  C MISS %s m=%d plus=%d minus=%d I=%d pred=%d'%(r['id'],r['m'],r['plus'],r['minus'],r['I'],e))
say('C: cells %d misses %d verdict %s'%(len(C),bad,'PASS' if bad==0 else 'FAIL'))
D=parse('test1/D.txt'); bad=0
for r in D:
    p=P['D']['%s_%d'%(r['id'],r['m'])]['sum_mu']
    if r['sum_mu']!=p: bad+=1; say('  D MISS %s m=%d got %d pred %d'%(r['id'],r['m'],r['sum_mu'],p))
say('D: cells %d misses %d verdict %s'%(len(D),bad,'PASS' if bad==0 else 'FAIL'))
for r in D: say('  D %s m=%d sum_mu=%d S=%d I=%d'%(r['id'],r['m'],r['sum_mu'],r['S'],r['I']))
E=parse('test1/E.txt'); miss=0;SI=0;SN=0
for r in E:
    p=P['E']['%s_%d'%(r['id'],r['m'])]
    ok=abs(r['I']-p['naive'])<=tol(p['naive']); miss+=not ok; SI+=r['I']; SN+=p['naive']
    say('  E %s m=%d I=%d naive=%.1f ratio=%.4f z=%.2f epsbar=%+.4f %s'%(r['id'],r['m'],r['I'],p['naive'],r['I']/p['naive'],(r['I']-p['naive'])/math.sqrt(p['naive']),r['sum_eps']/r['S'],'' if ok else 'MISS'))
say('E1: cells %d misses %d -> %s; E2 aggregate ratio %.5f -> %s'%(len(E),miss,'PASS' if miss<=3 else 'FAIL',SI/SN,'PASS' if 0.98<=SI/SN<=1.02 else 'FAIL'))
E3=parse('test1/E3.txt')
for r in E3: say('  E3 F17 m=%d epsbar=%+.4f I=%d'%(r['m'],r['sum_eps']/r['S'],r['I']))
say('E3: %s'%('PASS' if all(r['sum_eps']>0 for r in E3) else 'FAIL'))
open('eval1_out.txt','w').write('\n'.join(rep)+'\n')
