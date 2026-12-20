from lib import *
import math
def corr(x,y):
    n=len(x); mx=sum(x)/n; my=sum(y)/n
    sxy=sum((a-mx)*(b-my) for a,b in zip(x,y)); sx=sum((a-mx)**2 for a in x); sy=sum((b-my)**2 for b in y)
    return sxy/math.sqrt(sx*sy)
D={}
for n in range(10,23):
    C=load('C',n); S=load('S',n)
    D[n]=[C[h]/math.sqrt(2*S[h]) if S[h] else 0 for h in range(1<<n)]
for n in range(10,22):
    M=1<<n
    r1=corr(D[n][1:M],D[n+1][1:M])
    r2=corr(D[n][1:M],D[n+2][1:M]) if n+2 in D else None
    rt=corr(D[n+1][2:2*M:2],D[n][1:M])
    print(n,'corr(n,n+1) same h',round(r1,4),'corr(n,n+2)',None if r2 is None else round(r2,4),'corr(C(n,h),C(n+1,t h))',round(rt,4), '1/sqrt(M)',round(1/math.sqrt(M),4))
