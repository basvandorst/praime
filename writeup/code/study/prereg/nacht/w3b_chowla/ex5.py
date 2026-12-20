from lib import *
from collections import Counter,defaultdict
for n in range(6,23):
    C=load('C',n); S=load('S',n); N=1<<n
    cnt=Counter(); cntS=Counter(); bycls=defaultdict(Counter)
    for h in range(1,N):
        X=(S[h]-C[h])//2
        cnt[X%8]+=1; cntS[S[h]%8]+=1
        bycls[(issq(h), h&3)][X%4]+=1
    print(n,'X mod8',dict(sorted(cnt.items())),'N2 mod 8',dict(sorted(cntS.items())))
    if n in (16,20,22): print('   ',{k:dict(v) for k,v in sorted(bycls.items())})
