from sympy import primerange, isprime
import collections
N=2*10**6
P=list(primerange(2,N))
A=collections.Counter(); Bc=collections.Counter(); fam=collections.Counter(); famall=collections.Counter()
nA=nB=0; runsA=runsB=0; curA=curB=0; maxA=maxB=0
for p,q in zip(P,P[1:]):
    s=p+q
    a = pow(p,q,s)==p
    b = pow(q,p,s)==q
    h=(q-p)//2
    if a: nA+=1; A[q-p]+=1
    if b: nB+=1; Bc[q-p]+=1
    curA=curA+1 if a else 0; curB=curB+1 if b else 0; maxA=max(maxA,curA); maxB=max(maxB,curB)
    if h>1:
        r=p+h
        structured = r%(h+1)==0 and isprime(r//(h+1))
        if structured:
            famall[q-p]+=1
            if b: fam[q-p]+=1
twins=A[2]
print('pairs',len(P)-1,'A',nA,'B',nB,'twins(A gap2)',A[2],'B gap2',Bc[2],'maxrunA',maxA,'maxrunB',maxB)
print('A by gap',sorted(A.items())[:8]); print('B by gap',sorted(Bc.items())[:8])
print('B nontwin',nB-Bc[2],'of which p+h=(h+1)*prime:',sum(fam.values()),'; pairs with p+h=(h+1)*prime total',sum(famall.values()),'satisfy B:',sum(fam.values()))
print('family by gap (B-satisfied/total)',[(g,fam[g],famall[g]) for g in sorted(famall)[:8]])
# check algebraic reformulation
import random
for _ in range(2000):
    i=random.randrange(len(P)-1); p,q=P[i],P[i+1]; s=p+q
    assert (pow(p,q,s)==p)==(pow(p,q-1,s)==1) and (pow(q,p,s)==q)==(pow(p,p-1,s)==1)
print('reformulation ok')
