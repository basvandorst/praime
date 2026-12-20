from lib import *
import math,sys
from collections import defaultdict
n=int(sys.argv[1]); C=load('C',n);S=load('S',n);M=1<<n
feats={
 'wt mod 4':lambda h:wt(h)%4,
 'deg mod 2':lambda h:deg(h)%2,
 'vt':lambda h:min((h&-h).bit_length()-1,3),
 'h mod 7':lambda h:pmod(h,7),
 'h mod 11':lambda h:pmod(h,11),
 'deriv zero(h square)':lambda h:issq(h),
 'wt(h even part) mod2':lambda h:wt(h&0x5555555555)%2,
 'wt(h odd part) mod2':lambda h:wt(h&0xAAAAAAAAAA)%2,
 'n-deg h':lambda h:min(n-deg(h),6),
}
for name,fn in feats.items():
    g=defaultdict(lambda:[0,0.0])
    for h in range(1<<(n//2+2),M):
        z2=C[h]*C[h]/(2*S[h]); e=g[fn(h)]; e[0]+=1; e[1]+=z2
    print(f'{name:22s}',' '.join(f'{k}:{v[1]/v[0]:.4f}({v[0]})' for k,v in sorted(g.items())))
