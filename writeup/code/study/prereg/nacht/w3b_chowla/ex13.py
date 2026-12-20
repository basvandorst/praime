from lib import *
import math
for n in range(12,23):
    C=load('C',n);S=load('S',n);M=1<<n
    acc={}
    for h in range(1,M):
        if deg(h)<n//2: continue
        if issq(h): k='sq'
        elif issq(h>>1) and h&1==0: k='t*sq'
        else: continue
        z=C[h]/math.sqrt(2*S[h]); e=acc.setdefault(k,[0,0,0]); e[0]+=1;e[1]+=z;e[2]+=z*z
    print(n,{k:(v[0],round(v[1]/v[0],3),round(v[2]/v[0],3), round(v[1]/math.sqrt(v[0]),2)) for k,v in acc.items()})
