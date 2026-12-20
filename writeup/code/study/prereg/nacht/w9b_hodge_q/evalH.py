import gzip, sys
from collections import defaultdict
from fractions import Fraction as F
from np import newton, params, sdig
from lawg import Gg
for fn in sys.argv[1:]:
    miss=defaultdict(int); tot=defaultdict(int); e1=e2=n=0
    for line in gzip.open(fn,'rt'):
        z=list(map(int,line.split())); q,d,P,j,even=z[0],z[1],z[2],z[3],z[5]
        p,r=params(q); N=q**d-1
        sl=[s/r for s in newton(z[6:])]; n+=1
        a=Gg(N-j,q,d)-even; b=Gg(j,q,d)-even
        pred=F(sdig(j,p,r*d),r*(p-1))-1 if even else F(sdig(j,p,r*d)-sdig(j%(q-1),p,r),r*(p-1))
        e1+=sum(sl)==pred; e2+=sl.count(0)<=a and sl.count(1)<=b
        tot[P]+=1
        if not(sl.count(0)==a and sl.count(1)==b): miss[P]+=1
    print(f"== {fn}: pairs {n} sum law {e1}/{n} bound {e2}/{n}")
    for P in sorted(tot):
        tr=(P//q**(d-1))%q
        print(f"   P={P} trace_coeff={tr} classes={tot[P]} missing={miss[P]}")
