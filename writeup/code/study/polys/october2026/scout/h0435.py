import sys,time
from math import gcd
from sympy import isprime, primerange
K=int(sys.argv[1]); LIM=int(float(sys.argv[2])); PMAX=int(sys.argv[3])
P=list(primerange(2,PMAX+1))
R=[1.0]*(len(P)+1)
for i in range(len(P)-1,-1,-1): R[i]=R[i+1]*P[i]/(P[i]-1)
t0=time.time(); found=set()
def leaf(A,s,f):
    D=K*A-s-f
    if D<=0:
        if D==0: found.add(A)
        return
    B=s-f
    if B%D==0:
        p=B//D
        if p>1 and A%p and isprime(p): found.add(A*p)
def dfs(i,A,s,f):
    leaf(A,s,f)
    if time.time()-t0>100: return
    for j in range(i,len(P)):
        p=P[j]
        if A*p>LIM: break
        if (s/A)*R[j]+f/A < K: break
        q=p; ps=1+p; pf=p-1
        while A*q<=LIM:
            dfs(j+1,A*q,s*ps,f*pf)
            q*=p; ps+=q; pf*=p
dfs(0,1,1,1)
for m in sorted(found): print(m)
print('time',time.time()-t0)
