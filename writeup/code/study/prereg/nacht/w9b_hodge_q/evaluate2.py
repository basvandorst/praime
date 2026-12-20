import sys, gzip, math
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction as F
from np import params, sdig, newton
from lawg import Gg

@lru_cache(None)
def np_of(vals,r):
    return tuple(s/r for s in newton(list(vals)))

for fn in sys.argv[1:]:
    op=gzip.open if fn.endswith('.gz') else open
    n=0; nw=0; e1=e2=att=0; mid_by_att=Counter(); hp_eq=0; exc_j=defaultdict(Counter); Ps=set(); slopev=Counter()
    abcache={}
    with op(fn,'rt') as fh:
        for line in fh:
            a_=list(map(int,line.split()))
            q,d,P,j,osz,even=a_[:6]; vals=tuple(a_[6:])
            p,r=params(q); N=q**d-1
            sl=np_of(vals,r)
            n+=1; nw+=osz; Ps.add(P); slopev.update(sl)
            if j not in abcache:
                a=Gg(N-j,q,d)-even; b=Gg(j,q,d)-even
                pred=F(sdig(j,p,r*d),r*(p-1))-1 if even else F(sdig(j,p,r*d)-sdig(j%(q-1),p,r),r*(p-1))
                abcache[j]=(a,b,pred)
            a,b,pred=abcache[j]
            e1+= sum(sl)==pred
            n0=sl.count(0); n1=sl.count(1)
            e2+= n0<=a and n1<=b
            if n0==a and n1==b:
                att+=1
                mid_by_att.update(s for s in sl if 0<s<1)
                if r==1 and len(sl)==a+b: hp_eq+=1
            else:
                exc_j[j][tuple(str(s) for s in sl)]+=1
    nexc=n-att
    print(f"== {fn}: q={q} d={d} primes={len(Ps)} (P,orbit)={n} chars={nw}")
    print(f"  E1 sum law {e1}/{n}; E2 bound {e2}/{n}; counts attained {att}/{n} ({100*att/n:.3f}%); prime-q NP==HP {hp_eq}")
    print(f"  middle slopes among attained: {dict((str(k),v) for k,v in sorted(mid_by_att.items()))}")
    print(f"  all slope values: {dict((str(k),v) for k,v in sorted(slopev.items()))}")
    print(f"  missing-count j classes: {len(exc_j)}; total pairs {nexc}")
    for j in sorted(exc_j)[:40]:
        tot=sum(exc_j[j].values())
        print(f"   j={j} order={N//math.gcd(N,j)} {'E' if j%(q-1)==0 else 'O'} a,b={abcache[j][:2]} #P={tot} {dict(exc_j[j])}")
