import gmpy2, time
from sympy import primefactors, isprime
t0=time.time()
pairs=[(a,b) for a in range(1,13) for b in range(a+1,13)]
jobs=[]
for a,b in pairs:
    c=a+b; ab=a*b
    for l in set(primefactors(c*ab)):
        k=2; T=l*l
        while len(str(T))<=600:
            if (T-c)%ab==0:
                r=(T-c)//ab
                if r>0:
                    ok=all((r%q==0) or (T%q==0) for q in primefactors(ab)) and ((r%l==0) or (ab%l==0))
                    if ok: jobs.append((len(str(T)),a,b,l,k,r,T))
            k+=1; T*=l
jobs.sort()
print("jobs",len(jobs))
found=[]
for d,a,b,l,k,r,T in jobs:
    p=a*r+1; q=b*r+1
    if p==q or p<3: continue
    if gmpy2.is_prime(p,25) and gmpy2.is_prime(q,25):
        m=p*q
        f1=set(primefactors(m-1)) if m<10**60 else None
        f2=set(primefactors((p-1)*(q-1))) if m<10**60 else None
        print("FOUND a=%d b=%d T=%d^%d  p=%d digits, m=%d digits, radcheck=%s"%(a,b,l,k,len(str(p)),len(str(m)),(f1==f2) if f1 is not None else 'skipped(large)'),flush=True)
        if len(str(m))<80: print("   m =",m)
        found.append((a,b,l,k))
    if time.time()-t0>50: print("time cap at digits",d); break
print("elapsed %.1f"%(time.time()-t0),found)
