from lib import *
import math,sys
from collections import defaultdict
n=int(sys.argv[1]); C=load('C',n); N=1<<n; S=2**(n/2)
def rep(name,key):
    g=defaultdict(lambda:[0,0.0,0.0])
    for h in range(1,N):
        k=key(h); c=C[h]; e=g[k]; e[0]+=1; e[1]+=c; e[2]+=c*c
    print(name)
    for k in sorted(g):
        c,s,s2=g[k]; print('  ',k,c,'mean/S',round(s/c/S,4),'rms/S',round(math.sqrt(s2/c)/S,4))
rep('deg',deg)
rep('square',issq)
rep('vt',lambda h:min((h&-h).bit_length()-1,8))
rep('h mod t^2+t+1 ==0, h mod t+1',lambda h:(pmod(h,7)==0,pmod(h,3)))
rep('weight parity, v_t parity',lambda h:(wt(h)%2,((h&-h).bit_length()-1)%2))
