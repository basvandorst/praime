import subprocess,json
from feat import split,deg,pmod
def dump(co,m):
    return subprocess.run(['./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
def classes(s,m,b):
    tab={};bad=0
    for low in range(1<<m):
        e=s[low]
        if e=='0': continue
        h=(1<<m)|low; r=pmod(h,b) if deg(b)>0 else 0
        v=(1 if e=='+' else -1)*(-1)**m
        if tab.setdefault(r,v)!=v: bad+=1
    return tab,bad
T={};incons=0;m5=0
for c in range(2,256):
    a,b=split(c)
    if b==0: continue
    co=['%x'%c,'0','0','0','1']
    t6,b6=classes(dump(co,6),6,b); t7,b7=classes(dump(co,7),7,b)
    if b6 or b7 or t6!=t7: incons+=1; print('inconsistent',hex(c),b6,b7); continue
    t5,b5=classes(dump(co,5),5,b)
    if b5 or t5!=t6: m5+=1
    T['%x'%c]={'b':b,'table':{str(r):v for r,v in sorted(t6.items())}}
json.dump(T,open('x4_tables.json','w'),indent=0,sort_keys=True)
print('learned',len(T),'inconsistent',incons,'m5 deviations',m5)
import collections
kinds=collections.Counter()
for c,v in T.items():
    vals=list(v['table'].values()); kinds[(deg(v['b']),len(vals),sum(vals))]+=1
for k in sorted(kinds): print('deg b=%d adm=%d sum=%+d : %d c'%(k[0],k[1],k[2],kinds[k]))
