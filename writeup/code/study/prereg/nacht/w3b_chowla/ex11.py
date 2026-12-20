from lib import *
import math,sys
for n in (18,19,20,21,22):
    C=load('C',n);S=load('S',n);M=1<<n
    row=[]
    for d in range(0,n):
        lo=1<<d; hi=1<<(d+1)
        zs=[C[h]/math.sqrt(2*S[h]) for h in range(lo,hi)]
        m=sum(zs)/len(zs); v=sum(x*x for x in zs)/len(zs)
        row.append(f'{d}:{m:+.2f}/{v:.2f}')
    print(n,' '.join(row))
