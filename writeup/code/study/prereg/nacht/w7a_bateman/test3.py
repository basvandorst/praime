import subprocess,resource,json,time,math
resource.setrlimit(resource.RLIMIT_AS,(700000*1024,700000*1024))
from feat import split,deg,pmod
from lib import pi2
def dump(co,m): return subprocess.run(['nice','-n','10','./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
T=json.load(open('test2/tables_deg9.json'))
out=open('test3/R6.txt','w')
for cs,tab in sorted(T.items(),key=lambda kv:int(kv[0],16)):
    c=int(cs,16);a,b=split(c);tab={int(r):v for r,v in tab.items()}
    for m in (13,14,15):
        s=dump([cs,'0','0','0','1'],m);S=E=I=Ip=exc=0
        for low in range(1<<m):
            e=s[low]
            if e=='0': continue
            h=(1<<m)|low; r=pmod(h,b); pv=tab.get(r)
            mu=1 if e in '+J' else -1
            S+=1;E+=mu
            if e in 'IJ': I+=1
            if pv is None: exc+=1; continue
            if mu!=(-1)**m*pv: exc+=1
            if (-1)**m*pv==1 and e in 'IJ': Ip+=1
        out.write('%s %d S=%d sum_mu=%d I=%d exc=%d Iplus=%d\n'%(cs,m,S,E,I,exc,Ip)); out.flush()
out.write('DONE %s\n'%time.strftime('%H:%M:%S',time.gmtime()))
