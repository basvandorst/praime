import sys
from np import *
from collections import Counter
for fn in sys.argv[1:]:
    rows=load(fn)
    q=rows[0]['q']; d=rows[0]['d']; p,r=params(q)
    byj=defaultdict(set)
    for x in rows: byj[x['j']].add(tuple(x['sl']))
    dep=sum(1 for j in byj if len(byj[j])>1)
    allsl=Counter(s for x in rows for s in x['sl'])
    sumbad=0
    for x in rows:
        j=x['j']
        if x['even']: pred=F(sdig(j,p,r*d),r*(p-1))-1
        else: pred=F(sdig(j,p,r*d)-sdig(j%(q-1),p,r),r*(p-1))
        if sum(x['sl'])!=pred: sumbad+=1
    print(fn, 'chars',len(rows),'j-classes',len(byj),'P-dependent j',dep,'slope values',dict(allsl),'sumlaw bad',sumbad)
