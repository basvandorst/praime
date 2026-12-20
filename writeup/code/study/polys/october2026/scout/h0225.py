import numpy as np, sympy
N=3_000_000
A=np.arange(1,N+1,dtype=np.int64)
w=np.zeros(N)
for p in sympy.primerange(3,400):
    D=(1-4*A)%p
    qr=np.zeros(p,dtype=np.int64)
    for t in range(p): qr[(t*t)%p]=1
    leg=np.where(D==0,0,np.where(qr[D]==1,1,-1))
    r=1+leg
    w+=np.log((1-r/p)/(1-1/p))
w-=np.log(1+A/3e5)*0.0
score=w-np.log(np.log(A+3e5))
idx=np.argsort(-score)[:4000]
x=np.arange(0,1001,dtype=np.int64)
best=[]
lim=10**9
sieve=np.ones(lim//1000,dtype=bool)
for a in A[idx]:
    vals=x*x+x+int(a)
    c=sum(1 for v in vals if sympy.isprime(int(v)))
    best.append((c,int(a)))
best.sort(reverse=True)
print(best[:10])
