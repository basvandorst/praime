import math
N=10**7
s=bytearray([1])*(N+1); s[0]=s[1]=0
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
P=[i for i in range(N+1) if s[i]]
G=[P[i+1]-P[i] for i in range(len(P)-1)]
print("primes",len(P),"gaps",len(G))
from collections import Counter
c=Counter(G); print("top gaps",c.most_common(8))
# mod 30 transitions: self vs others
R=[1,7,11,13,17,19,23,29]; T={(a,b):0 for a in R for b in R}
for i in range(3,len(P)-1): T[(P[i]%30,P[i+1]%30)]+=1
tot=sum(T.values()); row={a:sum(T[(a,b)] for b in R) for a in R}
selfr=[T[(a,a)]*tot/(row[a]*row[a]) for a in R]; print("mod30 self ratio", [round(x,3) for x in selfr])
# last digit
D=[1,3,7,9]; L={(a,b):0 for a in D for b in D}
for i in range(3,len(P)-1): L[(P[i]%10,P[i+1]%10)]+=1
for a in D: r=sum(L[(a,b)] for b in D); print("last",a,[round(100*L[(a,b)]/r,1) for b in D])
# walk end
x=y=0; dirs=[(1,0),(0,1),(-1,0),(0,-1)]
for g in G[:200000]: dx,dy=dirs[(g//2)%4]; x+=dx;y+=dy
print("walk end",x,y)
# theta error
th=0; mx=0
for p in P: th+=math.log(p)
print("x-theta at 1e7:",N-th, "sqrt",math.sqrt(N))
# merit
# autocorr
import statistics
g=G[1000:]; m=statistics.fmean(g); v=statistics.pvariance(g)
ac=[sum((g[i]-m)*(g[i+k]-m) for i in range(0,len(g)-k,7))/(len(range(0,len(g)-k,7))*v) for k in range(1,13)]
print("autocorr", [round(a,4) for a in ac])
# transitions equal gaps ratio
pairs=Counter(zip(G[1000:],G[1001:])); n=len(G)-1001; cg=Counter(G[1000:])
for a in (2,4,6,8,10,12,30): print("equal-gap ratio",a, round(pairs[(a,a)]*n/(cg[a]**2),3))
# ratio r spikes
print("r=1 share", sum(1 for i in range(1000,len(G)-1) if G[i]==G[i+1])/(len(G)-1001))
# sacks twins
print("twins<=1e7", c[2])
