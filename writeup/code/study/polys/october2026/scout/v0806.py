from math import gcd
res=set()
for L in range(2,16):
    for n in range(2,10):
        for s in range(1,L):
            k=L-s
            D=n*10**s-1; T=10**k-n
            g=gcd(D,T); A=T//g; B=D//g
            t=1
            while True:
                a=t*A; b=t*B
                if a>=10**k or b>=10**s: break
                if a>=10**(k-1) and b>=10**(s-1):
                    m=a*10**s+b
                    assert n*m==b*10**k+a
                    res.add((m,n,s))
                t+=1
ms=sorted(set(m for m,_,_ in res))
for m in ms:
    print(m, [(n,s) for mm,n,s in sorted(res) if mm==m])
