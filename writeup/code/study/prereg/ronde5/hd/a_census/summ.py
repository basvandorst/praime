import sys, collections
from math import gcd
def lk(e,m):
    for k in range(1,e):
        if e%k==0 and ((1<<k)-1)%m==0 and m>1: return k
    return 0
agg=collections.defaultdict(lambda: dict(n=0,conf=0,lit=0,dens=collections.Counter(),dblch=0,orbit_bad=0,orbits=0,orbits_conf=0))
for fn in sys.argv[1:]:
    for line in open(fn):
        f=line.split()
        if f[0]!='G': continue
        e,P,m,k,cls,nch=int(f[1]),int(f[2]),int(f[3]),int(f[4]),int(f[5]),int(f[6])
        minc,maxc,minl,maxl,mind,maxd,hok=int(f[8]),int(f[9]),int(f[11]),int(f[12]),int(f[14]),int(f[15]),int(f[17])
        dens=[int(x) for x in f[19:]]
        a=agg[(e,m,k,cls)]
        a['n']+=nch; a['orbits']+=1
        if maxc>0: a['orbits_conf']+=1
        if minc!=maxc or not hok or mind!=maxd: a['orbit_bad']+=1
        if minc>0: a['conf']+=nch
        elif maxc>0: a['conf']+=0
        if maxd>0: a['dblch']+=nch
        for d in dens: a['dens'][d]+=1
print("e m k cls reps orbits orbits_with_conf_pair reps_in_conf_orbits orbit_inconsistent dbl_orbit_reps denominators(rule 2m(e/k) ok?)")
for key in sorted(agg):
    e,m,k,cls=key; a=agg[key]
    bad=[d for d in a['dens'] if k and (2*m*(e//k))%d]
    print(e,m,k,cls,a['n'],a['orbits'],a['orbits_conf'],a['conf'],a['orbit_bad'],a['dblch'],dict(sorted(a['dens'].items())), ("HD3-bad:"+str(bad)) if bad else "")
