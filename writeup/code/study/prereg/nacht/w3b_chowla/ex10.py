from lib import *
import math,sys
from collections import defaultdict
n=int(sys.argv[1]); C=load('C',n);S=load('S',n);M=1<<n
SM=[2,3,7,11,13,19,25,31]
g=defaultdict(lambda:[0,0.0,0])
for h in range(1,M):
    w=sum(1 for P in SM if pmod(h,P)==0)
    z2=C[h]*C[h]/(2*S[h]); e=g[w]; e[0]+=1; e[1]+=z2; e[2]+= (z2>16)
for w in sorted(g): c,s,t=g[w]; print(n,'omega_small',w,'count',c,'mean z^2',round(s/c,4),'frac z^2>16',round(t/c*1e4,2),'e-4 (gauss 0.63)')
