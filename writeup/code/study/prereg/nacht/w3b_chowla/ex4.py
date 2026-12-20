from lib import *
import math,sys
from collections import defaultdict
for n in range(10,23):
    C=load('C',n); S=load('S',n); N=1<<n
    num=sum(C[h]*C[h] for h in range(1,N)); den=sum(2*S[h] for h in range(1,N))
    # class by vt>=2
    g=defaultdict(lambda:[0,0])
    for h in range(1,N):
        k=(min((h&-h).bit_length()-1,2)>=2, pmod(h,9)==0)
        g[k][0]+=C[h]*C[h]; g[k][1]+=2*S[h]
    m4=sum((C[h]/math.sqrt(2*S[h]))**4 for h in range(1,N))/(N-1)
    print(n,'sumC2/sum2N2',round(num/den,4),{k:round(v[0]/v[1],3) for k,v in sorted(g.items())},'kurt',round(m4,3))
