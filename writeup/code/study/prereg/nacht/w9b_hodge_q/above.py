import gzip, sys
from itertools import accumulate
from functools import lru_cache
from np import newton, params
from evaluate3 import TP
@lru_cache(None)
def npq(vals,r): return tuple(s/r for s in newton(list(vals)))
tot=0; below=0; eq=0
for fn in sys.argv[1:]:
    op=gzip.open if fn.endswith('.gz') else open
    b=0; n=0; e=0
    for line in op(fn,'rt'):
        z=list(map(int,line.split())); q,d,j=z[0],z[1],z[3]; p,r=params(q)
        sl=npq(tuple(z[6:]),r); t=TP(q,d,j)
        A=list(accumulate(sl)); B=list(accumulate(t))
        n+=1
        if any(x<y for x,y in zip(A,B)): b+=1
        if sl==t: e+=1
    print(f"{fn}: pairs {n} NP below TP somewhere: {b}; NP==TP {e} ({100*e/n:.3f}%)"); tot+=n; below+=b
print('TOTAL',tot,'below',below)
