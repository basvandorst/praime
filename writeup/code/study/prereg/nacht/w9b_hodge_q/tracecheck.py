import gzip, sys
from np import newton, params
from lawg import Gg
for fn in sys.argv[1:]:
    op=gzip.open if fn.endswith('.gz') else open
    allP=set(); excP=set()
    for line in op(fn,'rt'):
        z=list(map(int,line.split())); q,d,P,j,even=z[0],z[1],z[2],z[3],z[5]
        p,r=params(q); N=q**d-1
        allP.add(P)
        sl=[s/r for s in newton(z[6:])]
        a=Gg(N-j,q,d)-even; b=Gg(j,q,d)-even
        if not(sl.count(0)==a and sl.count(1)==b): excP.add(P)
    top=lambda P: (P//q**(d-1))%q
    tz_all=sum(1 for P in allP if top(P)==0); tz_exc=sum(1 for P in excP if top(P)==0)
    print(f"{fn}: P={len(allP)} trace0={tz_all} | P with any miss={len(excP)} of which trace0={tz_exc}; trace0 P all missing? {tz_exc==tz_all}")
