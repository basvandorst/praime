import numpy as np
exec(open('add1.py').read().split("two=np.zeros")[0])
two=np.zeros(N+1,bool); q=np.nonzero(odd[:N//2+1])[0]; two[2*q]=True
c1=conv(odd,two)[:N+1]
PL=np.nonzero(odd)[0]
for n in (500001,500003,612345,999999,750001):
    qq=PL[PL<=(n-3)//2]; print(n,int(c1[n]),int(s[n-2*qq].sum()))
n=np.arange(N//2|1,N,2); v=c1[n].astype(float); med=np.median(v[s[n]])
for p in (3,5,7,11):
    sel=(n%p==0)
    for r in (3,5,7,11,13):
        if r<p: sel&=(n%r!=0)
    print(p,np.median(v[sel])/med, np.mean(v[sel])/np.mean(v[s[n]]))
import random
rnd=random.Random(3); blocks=sorted(rnd.sample(range(0,122),16)); print(blocks)
idx=np.concatenate([np.arange(b*2048,(b+1)*2048) for b in blocks]); nn=n[idx]; vv=v[idx]
print("16 blocks: median ratio for 3:",np.median(vv[nn%3==0])/np.median(vv[s[nn]]))
for b in blocks[:4]:
    i=np.arange(b*2048,(b+1)*2048); print(b,np.median(v[i][n[i]%3==0])/np.median(v[i][s[n[i]]]))
