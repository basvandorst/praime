import numpy as np, gmpy2, sys, time
from sympy import factorint, primefactors
P=[2,3,5,7,11,13]
LIM=10**16
sm=[1]
for p in P:
    new=[]
    for x in sm:
        y=x
        while y<=LIM:
            new.append(y); y*=p
    sm=new
T=np.array(sorted(x for x in sm if x>=10**9),dtype=np.int64)
print("smooth T count",len(T))
Tmod={l:(T%l==0) for l in P}
small=sorted(x for x in sm if x<=40)
t0=time.time()
found=[]
for ia,a in enumerate(small):
    for b in small:
        if b<=a: continue
        c=a+b; ab=a*b
        m1=((T-c)%ab==0)
        if not m1.any(): continue
        Ts=T[m1]; r=(Ts-c)//ab
        ok=np.ones(len(Ts),dtype=bool)
        for l in set(P)|set(primefactors(ab)):
            tl=(Ts%l==0); rl=(r%l==0)
            if ab%l==0:
                ok&= rl | (c%l==0)
            else:
                ok&= (~tl) | rl
        ok&= r>0
        for Tv,rv in zip(Ts[ok],r[ok]):
            Tv=int(Tv); rv=int(rv)
            p=a*rv+1; q=b*rv+1
            if p==q or not gmpy2.is_prime(p) or not gmpy2.is_prime(q): continue
            m=p*q
            rad=lambda n: 1 if n==1 else eval('*'.join(map(str,primefactors(n))))
            if rad(m-1)==rad((p-1)*(q-1)):
                found.append((m,p,q,a,b,rv,Tv))
                print("FOUND m=%d = %d * %d  (a=%d b=%d r=%d T=%d) digits=%d"%(m,p,q,a,b,rv,Tv,len(str(m))),flush=True)
    if time.time()-t0>45: print("time cap at a=",a); break
print("elapsed",time.time()-t0,"found",len(found))
