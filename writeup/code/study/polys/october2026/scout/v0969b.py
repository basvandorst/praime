import numpy as np, gmpy2, time
from sympy import factorint, primefactors
P=[2,3,5,7,11,13]
LIM=10**18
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
small=sorted(x for x in sm if x<=120)
print("a,b candidates",len(small))
t0=time.time()
found={}
for a in small:
    for b in small:
        if b<=a: continue
        c=a+b; ab=a*b
        m1=((T-c)%ab==0)
        if not m1.any(): continue
        Ts=T[m1]; r=(Ts-c)//ab
        ok=r>0
        for l in set(P)|set(primefactors(ab)):
            tl=(Ts%l==0); rl=(r%l==0)
            if ab%l==0: ok&= rl | (c%l==0)
            else: ok&= (~tl) | rl
        for Tv,rv in zip(Ts[ok],r[ok]):
            Tv=int(Tv); rv=int(rv)
            p=a*rv+1; q=b*rv+1
            if p==q or not gmpy2.is_prime(p) or not gmpy2.is_prime(q): continue
            m=p*q
            if m in found: continue
            f1=factorint(m-1); f2=factorint((p-1)*(q-1))
            if set(f1)==set(f2):
                found[m]=(p,q,a,b,rv,Tv,f1,f2)
                print("FOUND m=%d (%d digits) = %d * %d  a=%d b=%d r=%d T=%d"%(m,len(str(m)),p,q,a,b,rv,Tv),flush=True)
                print("   m-1 =",f1); print("   phi =",f2,flush=True)
    if time.time()-t0>50: print("time cap at a=",a); break
print("elapsed",time.time()-t0,"distinct m",len(found))
for m in sorted(found): print(m, found[m][:2])
