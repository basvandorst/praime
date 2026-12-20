import sys
from collections import Counter, defaultdict
from np import *
from law import hodge, G
for fn in sys.argv[1:]:
    rows=load(fn)
    q=rows[0]['q']; d=rows[0]['d']; p,r=params(q); N=q**d-1; base=N//(q-1)
    n=len(rows); nw=sum(x['osz'] for x in rows)
    c1=c2=c3slope=eq=0; c4bad=0; c5bad=0; exc=[]; slopevals=Counter()
    for x in rows:
        j=x['j']; sl=x['sl']; h=hodge(q,d,j)
        pred=F(sdig(j,p,r*d),r*(p-1))-1 if x['even'] else F(sdig(j,p,r*d)-sdig(j%(q-1),p,r),r*(p-1))
        c1+= sum(sl)==pred
        c2+= sl.count(0)<=h.count(0) and sl.count(1)<=h.count(1)
        c3slope+= all(s in (0,F(1,2),1) for s in sl)
        slopevals.update(sl)
        if sl==h: eq+=1
        else:
            exc.append(x)
            if j%base!=0: c4bad+=1
    excw=sum(x['osz'] for x in exc)
    print(f"== {fn}: q={q} d={d} primes={len(set(x['P'] for x in rows))} (P,orbit)={n} chars={nw}")
    print(f"  C1 sum law {c1}/{n}; C2 bound {c2}/{n}; slopes in {{0,1/2,1}} {c3slope}/{n}; NP==HP {eq}/{n}; non-HP {len(exc)} ({100*len(exc)/n:.2f}%), chars {excw}/{nw}")
    print(f"  non-HP with j not multiple of N/(q-1): {c4bad}; slope values {dict((str(k),v) for k,v in sorted(slopevals.items()))}")
    byj=defaultdict(list)
    for x in exc: byj[x['j']].append(x)
    for j in sorted(byj):
        pats=Counter(tuple(str(s) for s in x['sl']) for x in byj[j])
        print(f"   j={j} digits={[(j//p**e)%p for e in range(r*d)]} {'even' if x['even'] else 'odd'} order={N//__import__('math').gcd(N,j)} HP={[str(s) for s in hodge(q,d,j)]} #P={len(byj[j])} patterns={dict(pats)}")
