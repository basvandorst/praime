import subprocess,resource,json,time
resource.setrlimit(resource.RLIMIT_AS,(700000*1024,700000*1024))
from feat import split,deg,pmod,factor
from fitchar2 import fit
def dump(co,m): return subprocess.run(['nice','-n','10','./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
def mulmod(a,b,m):
    r=0
    while b:
        if b&1: r^=a
        b>>=1;a<<=1
    return pmod(r,m)
def gcd(a,b):
    while b: a,b=b,pmod(a,b)
    return a
out=open('test2/R5.txt','w')
tabs={}
for c in range(512,1024):
    a,b=split(c); co=['%x'%c,'0','0','0','1']
    tabm={};incons=0;sqexc=0;Iplus=0
    for m in (10,11,12):
        s=dump(co,m);tab={}
        for low in range(1<<m):
            h=(1<<m)|low; r=pmod(h,b); x=pmod(mulmod(mulmod(r,r,b),mulmod(r,r,b),b)^pmod(c,b),b)
            adm=(gcd(x,b)==1) if x else False
            e=s[low]
            if (e!='0')!=adm: sqexc+=1
            if e=='0': continue
            v=(1 if e=='+' else -1)*(-1)**m
            if tab.setdefault(r,v)!=v: incons+=1
        tabm[m]=tab
    same=(tabm[10]==tabm[11]==tabm[12])
    for m in (10,11,12):
        pass
    tab=tabm[12]
    fs=factor(b); sqf=len(set(fs))==len(fs)
    kind='irr' if len(fs)==1 else ('sqf' if sqf else 'nonsqf')
    f=fit(c,b,tab) if sqf else None
    nf=len(f) if f is not None else -1
    tabs['%x'%c]={str(r):v for r,v in tab.items()}
    out.write('%x b=%d kind=%s incons=%d same=%d sqexc=%d adm=%d sum=%d nfits=%d\n'%(c,b,kind,incons,same,sqexc,len(tab),sum(tab.values()),nf)); out.flush()
json.dump(tabs,open('test2/tables_deg9.json','w'))
out.write('DONE %s\n'%time.strftime('%H:%M:%S',time.gmtime()))
