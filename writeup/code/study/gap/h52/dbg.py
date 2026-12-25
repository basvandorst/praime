import numpy as np, math
from deficit_model import *
R=20000
D = directions((60*R)**(1/3)); q,p,n,N = D.T
t=np.sqrt(n.astype(float)); s=N/n
bad=0; tot=0; worst=[]
for i in range(len(n)):
    if abs(t[i]-round(t[i]))<1e-9: continue
    for (k1,k2,j,sg) in resonances(int(n[i]),int(N[i])):
        tot+=1
        for r in (R, R+1, R+777):
            G=r*t[i]; m0=math.floor(G); ph=G-m0; th=((m0%int(n[i]))*int(N[i])%int(n[i]))/n[i]
            c=offset(sg,r,j,k2,n[i])
            x=k1*ph+k2*th+k2*s[i]*ph+c; res=abs(x-round(x))
            if res>1e-4:
                bad+=1; worst.append((res,int(q[i]),int(p[i]),int(n[i]),int(N[i]),k1,k2,j,sg,r))
print("resonances",tot,"bad",bad)
for w in sorted(worst,reverse=True)[:12]: print(w)
