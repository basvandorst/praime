# Residue sieve: f_M(n) = smallest a >= ceil(sqrt n) with a^2 - n a square modulo M. Compare with true f on semiprimes.
from math import isqrt
import itertools
def csq(n): r=isqrt(n); return r+(r*r<n)
pr=[p for p in range(3,400) if all(p%d for d in range(2,isqrt(p)+1))]
S=[(p*q,p,q) for p,q in itertools.combinations(pr,2) if p*q<5000]
DATA=[15,21,39,55,57]; HOLD=[33,35,51,65,77,85,91,95,115,119]
def sieve_fn(M):
    sq={x*x%M for x in range(M)}
    def f(n):
        a=csq(n)
        while (a*a-n)%M not in sq: a+=1
        return a
    return f
print("M | data 5/5? | hold /10 | alle semipriemen <5000 (%) | gem. aantal stappen")
for M in [1,3,4,5,7,8,9,12,15,16,20,21,24,28,35,40,48,60,72,84,105,120,140,168,210,240,420,840,1680,2520]:
    f=sieve_fn(M)
    d=sum(f(n)==(p+q)//2 for n,p,q in S if n in DATA); h=sum(f(n)==(p+q)//2 for n,p,q in S if n in HOLD)
    tot=sum(f(n)==(p+q)//2 for n,p,q in S)
    print(f"{M:5d} | {d}/5 | {h}/10 | {100*tot/len(S):5.1f}% |", end=" ")
    # which data/hold fail
    fails=[n for n,p,q in S if (n in DATA or n in HOLD) and f(n)!=(p+q)//2]
    print("mist:",fails)
# distribution of f - ceil(sqrt n)
from collections import Counter
c=Counter((p+q)//2-csq(p*q) for n,p,q in S)
print("verdeling f-ceil(sqrt n) over",len(S),"semipriemen:",sorted(c.items())[:15])
print("bovengrens f <= (n+9)/6 (p>=3):",all((p+q)//2<=(n+9)/6 for n,p,q in S))
print("f = (n+9)/6 precies als p=3:",all(((p+q)//2==(n+9)//6)==(p==3) for n,p,q in S))
