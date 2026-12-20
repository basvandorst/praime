import json,subprocess
from feat import split,deg,pmod
from make_pred import mulmod,resid
T=json.load(open('x4_tables.json'))
def dump(co,m): return subprocess.run(['./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
bad=0;n=0
for j,m in ((2,3),(3,2)):
    for cs,v in T.items():
        b=v['b'];tab={int(r):s for r,s in v['table'].items()};db=max(deg(b),0)
        S=0;E=0
        for r in resid(b):
            x=r
            for _ in range(j-1): x=mulmod(x,r,b)
            if x in tab: S+=1;E+=tab[x]
        E=E*(-1)**(j*m)*2**(m-db) if m>=db else None
        if E is None: continue
        S=S*2**(m-db)
        co=['%x'%int(cs,16)]+['0']*(4*j-1)+['1']
        s=dump(co,m); p=s.count('+');q=s.count('-')+s.count('I')
        n+=1
        if p-q!=E or p+q!=S: bad+=1; print('MISS X^%d+%s m=%d pred %d/%d got %d/%d'%(4*j,cs,m,E,S,p-q,p+q))
print('checked',n,'bad',bad)
