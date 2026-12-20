import sys, gzip
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from np import params, sdig, newton
from lawg import Gg
def ell(k,q):
    s=0
    while k: s+=k%q; k//=q
    return s
@lru_cache(None)
def np_of(vals,r): return tuple(s/r for s in newton(list(vals)))
@lru_cache(None)
def TP(q,d,j):
    p,r=params(q); N=q**d-1; even=(j%(q-1)==0); deg=d-2 if even else d-1; k=N-j
    a=[ell((k*p**i)%N,q)//(q-1)-even for i in range(r)]
    return tuple(F(sum(1 for x in a if m>x),r) for m in range(1,deg+1))
for fn in (sys.argv[1:] if __name__=='__main__' else []):
    op=gzip.open if fn.endswith('.gz') else open
    n=att=tp_ok=e1=e2=0; bad=Counter(); midc=Counter(); Ps=set()
    for line in op(fn,'rt'):
        z=list(map(int,line.split())); q,d,P,j,osz,even=z[:6]; vals=tuple(z[6:])
        p,r=params(q); N=q**d-1; Ps.add(P)
        sl=np_of(vals,r); n+=1
        a=Gg(N-j,q,d)-even; b=Gg(j,q,d)-even
        pred=F(sdig(j,p,r*d),r*(p-1))-1 if even else F(sdig(j,p,r*d)-sdig(j%(q-1),p,r),r*(p-1))
        e1+=sum(sl)==pred; e2+= sl.count(0)<=a and sl.count(1)<=b
        if sl.count(0)==a and sl.count(1)==b:
            att+=1; t=TP(q,d,j)
            midc.update(str(s) for s in sl if 0<s<1)
            if sl==t: tp_ok+=1
            else: bad[(j,tuple(map(str,sl)),tuple(map(str,t)))]+=1
    print(f"== {fn}: q={q} d={d} primes={len(Ps)} (P,orbit)={n} sum law {e1}/{n} bound {e2}/{n} attained {att}/{n} ({100*att/n:.3f}%) NP==TP among attained {tp_ok}/{att}")
    print(f"   middle slopes among attained {dict(midc)}; TP failures (distinct) {len(bad)} {list(bad.items())[:6]}")
