import json,subprocess,sys,resource,time
resource.setrlimit(resource.RLIMIT_AS,(700000*1024,700000*1024))
from feat import split,deg,pmod
T=json.load(open('x4_tables.json'))
def dump(co,m): return subprocess.run(['nice','-n','10','./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
def mulmod(a,b,m):
    r=0
    while b:
        if b&1: r^=a
        b>>=1;a<<=1
    return pmod(r,m) if deg(m)>0 else 0
part=sys.argv[1]
out=open('test1/%s.txt'%part,'w')
def w(s): out.write(s+'\n'); out.flush()
if part=='R' or part.startswith('B'):
    j={'R':1,'B8':2,'B12':3,'B16':4}[part]
    ms={'R':range(8,16),'B8':range(4,8),'B12':range(3,6),'B16':range(2,4)}[part]
    for cs,v in sorted(T.items()):
        b=v['b'];tab={int(r):s for r,s in v['table'].items()}
        co=['%x'%int(cs,16)]+['0']*(4*j-1)+['1']
        for m in ms:
            s=dump(co,m); exc=0;S=0;E=0;I=0;Iplus=0
            for low in range(1<<m):
                e=s[low]
                h=(1<<m)|low
                x=h
                for _ in range(j-1): x=mulmod(x,h,b) if deg(b)>0 else 0
                r=pmod(x,b) if deg(b)>0 else 0
                predv=tab.get(r)
                if e=='0':
                    if predv is not None: exc+=1
                    continue
                mu=1 if e=='+' else -1
                S+=1;E+=mu
                if e=='I': I+=1
                if predv is None: exc+=1; continue
                pm=(-1)**(j*m)*predv
                if mu!=pm: exc+=1
                if pm==1 and e=='I': Iplus+=1
            w('%s %d S=%d sum_mu=%d I=%d exc=%d Iplus=%d'%(cs,m,S,E,I,exc,Iplus))
elif part in ('C','D','E','E3'):
    P=json.load(open('predictions_1.json'))
    if part=='C':
        for key in sorted(P['C']):
            c,m=key.split('_');m=int(m)
            s=dump([c,'0','0','0','0','0','1'],m)
            p=s.count('+');q=s.count('-')+s.count('I');I=s.count('I')
            w('%s %d plus=%d minus=%d I=%d'%(c,m,p,q,I))
    if part=='D':
        for key in sorted(P['D'],key=lambda k:(k.split('_')[0],int(k.split('_')[1]))):
            c,m=key.split('_');m=int(m)
            s=dump([c,'0','1'],m)
            p=s.count('+');q=s.count('-')+s.count('I')
            w('%s %d sum_mu=%d S=%d I=%d'%(c,m,p-q,p+q,s.count('I')))
    if part=='E':
        for key in sorted(P['E'],key=lambda k:(k.split('_')[0],int(k.split('_')[1]))):
            co=P['E'][key]['co'];m=int(key.split('_')[1])
            s=dump(co,m)
            p=s.count('+')+s.count('J');q=s.count('-')+s.count('I')
            w('%s %d I=%d sum_eps=%d S=%d'%(key.split('_')[0],m,s.count('I')+s.count('J'),p-q,p+q))
    if part=='E3':
        for m in range(8,14):
            s=dump(['7','0','0','1','1'],m)
            p=s.count('+');q=s.count('-')+s.count('I')
            w('F17 %d I=%d sum_eps=%d S=%d'%(m,s.count('I'),p-q,p+q))
w('DONE %s'%time.strftime('%H:%M:%S',time.gmtime()))
