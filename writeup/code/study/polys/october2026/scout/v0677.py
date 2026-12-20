import numpy as np
from math import isqrt
N=3_000_000
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,isqrt(N)+1):
    if s[i]: s[i*i::i]=False
pr=np.nonzero(s)[0]
idx=-np.ones(N+1,np.int64); idx[pr]=np.arange(len(pr))
# first neighbour index: for each prime p, sorted list of partners q; degree in G[P] = #partners <= P
from collections import defaultdict
partners=[[] for _ in pr]
for k in range(2,isqrt(2*N)+1):
    t=k*k
    for p in pr[pr<t//2+1]:
        q=t-p
        if q<=p or q>N: continue
        if s[q]:
            partners[idx[p]].append(q); partners[idx[q]].append(p)
for l in partners: l.sort()
# per P: count primes with degree 0, degree 1 ; incremental
deg=np.zeros(len(pr),np.int64)
zero=0; one=0; pi1=0; pi3=0; res=[]
for j,p in enumerate(pr):
    p=int(p)
    if p%4==1: pi1+=1
    elif p%4==3: pi3+=1
    d=0
    for q in partners[j]:
        if q<p:
            i=idx[q]
            if deg[i]==0: zero-=1; one+=1
            elif deg[i]==1: one-=1
            deg[i]+=1; d+=1
    deg[j]=d
    if d==0: zero+=1
    elif d==1: one+=1
    A=1+pi1; B=pi3
    res.append((p,zero,one,A-B))
cand_path=[(p,o,dd) for p,z,o,dd in res if z==0 and o<=2 and abs(dd)<=1]
cand_cyc=[(p,o,dd) for p,z,o,dd in res if z==0 and o==0 and dd==0]
first=[r for r in res if r[1]==0 and r[2]<=2][:3]
print('first deg-ok',first)
print('path cands',len(cand_path),cand_path[:20])
print('cycle cands',len(cand_cyc),cand_cyc[:20])
for P in (238373,409271):
    print(P,[r for r in res if r[0]==P])
side=lambda p: 'A' if (p==2 or p%4==1) else 'B'
deg=np.zeros(len(pr),np.int64); ones=set(); zero=0; pi1=0; pi3=0; good=[]; cyc=[]
for j,p in enumerate(pr):
    p=int(p)
    if p%4==1: pi1+=1
    elif p%4==3: pi3+=1
    d=0
    for q in partners[j]:
        if q<p:
            i=idx[q]
            if deg[i]==0: zero-=1; ones.add(q)
            elif deg[i]==1: ones.discard(q)
            deg[i]+=1; d+=1
    deg[j]=d
    if d==0: zero+=1
    elif d==1: ones.add(p)
    dd=1+pi1-pi3
    if zero or len(ones)>2 or abs(dd)>1: continue
    need={-1:'BB',0:'AB',1:'AA'}[dd]
    os=''.join(sorted(side(q) for q in ones))
    ok=all(c in need for c in os) and (len(os)<2 or os==''.join(sorted(need)))
    if ok: good.append((p,dd,sorted(ones)))
    if dd==0 and not ones: cyc.append(p)
print('refined path cands',len(good),good[:8],good[-3:])
print('cycle',cyc[:5])
# where does dd hover near 0 beyond the min-degree threshold
