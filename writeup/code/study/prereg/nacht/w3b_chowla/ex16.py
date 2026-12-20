from lib import *
import math
for n in range(14,23):
    C=load('C',n);S=load('S',n);M=1<<n
    acc={}
    for h in range(1<<(n//2),M):
        fx= subst1(h)==h
        sq=issq(h)
        if not (fx or sq): continue
        k=('fixed' if fx else '')+('sq' if sq else '')
        z2=C[h]*C[h]/(2*S[h]); e=acc.setdefault(k,[0,0.0]); e[0]+=1; e[1]+=z2
    print(n,{k:(v[0],round(v[1]/v[0],3)) for k,v in sorted(acc.items())})
