import json,math,collections
from lib import pi2
T=json.load(open('test2/tables_deg9.json'))
exc=Ip=0;agg=collections.defaultdict(lambda:[0,0.0,0.0]);kag=collections.defaultdict(lambda:[0,0.0,0.0])
for l in open('test3/R6.txt'):
    if l.startswith('DONE'): continue
    p=l.split(); c=p[0]; m=int(p[1]); d={k:int(v) for k,v in (kv.split('=') for kv in p[2:])}
    exc+=d['exc']; Ip+=d['Iplus']
    tab=list(T[c].values()); mean=sum(tab)/len(tab); kap=1-(-1)**m*mean
    nv=2**m*pi2(4*m)/2**(4*m)
    a=agg[m]; a[0]+=d['I']; a[1]+=nv*kap; a[2]+=nv
    k=kag[round(kap,4)]; k[0]+=d['I']; k[1]+=nv*kap; k[2]+=nv
print('R6a exceptions',exc,'R6b irreducibles in + classes',Ip)
ok=True
for m in sorted(agg):
    I,P,N=agg[m]; t=3*math.sqrt(8*P)+0.01*P; o=abs(I-P)<=t; ok&=o
    print(' m=%d I=%d pred=%.1f ratio=%.4f naive=%.1f ratio_naive=%.4f %s'%(m,I,P,I/P,N,I/N,'ok' if o else 'MISS'))
print('R6c',('PASS' if ok else 'FAIL'))
ok=True
for k in sorted(kag):
    I,P,N=kag[k]
    if P<1000: print(' kappa=%.4f I=%d (pred %.1f) not tested'%(k,I,P)); continue
    t=3*math.sqrt(8/P)+0.01; o=abs(I/P-1)<=t; ok&=o
    print(' kappa=%.4f I=%d pred=%.1f I/pred=%.4f I/naive=%.4f tol=%.4f %s'%(k,I,P,I/P,I/N,t,'ok' if o else 'MISS'))
print('R6d',('PASS' if ok else 'FAIL'))
