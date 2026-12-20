import sys
from np import *
rows=load(sys.argv[1])
seen={}
for x in rows:
    key=x['j']; c=(x['sl'].count(0),sum(1 for s in x['sl'] if 0<s<1),x['sl'].count(1))
    seen.setdefault(key,set()).add((c,tuple(s for s in x['sl'] if 0<s<1)))
q=rows[0]['q'];d=rows[0]['d'];p,r=params(q);N=q**d-1
for j in sorted(seen):
    k=N-j
    dig=[(j//p**e)%p for e in range(r*d)]
    print(j,'digits(lsb first)',dig,'even' if j%(q-1)==0 else 'odd ','s(j)=',sdig(j,p,r*d),'s(k)=',sdig(k,p,r*d),sorted(seen[j]))
