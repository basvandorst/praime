import sys, gmpy2
from gmpy2 import mpz, is_prime
from sympy import primerange
from functools import lru_cache
R1=int(sys.argv[1]) if len(sys.argv)>1 else 139
primes=[p for p in primerange(2,R1+1)]
def roots(r, target):
    return [x for x in range(1,r) if (x*((x*x-x+R1)%r))%r==target%r]
# DAG: edge r -> r' (r'<r) if g(p)=r' mod r solvable. Final node 2 (N odd automatically).
succ={}
for r in primes:
    succ[r]=[s for s in primes if s<r and roots(r,s)]
@lru_cache(None)
def longest(r):
    if r==2: return (1,(2,))
    best=(0,None)
    for s in succ[r]:
        L,path=longest(s)
        if L and L+1>best[0]: best=(L+1,(r,)+path)
    return best
L,chain=longest(R1)
print("chain primes:",L,chain,"residue count:",L+1)
# CRT: p = root mod r for consecutive pairs; collect all root choices (take first root each)
from sympy.ntheory.modular import crt
mods=[];res=[]
for i in range(len(chain)-1):
    r,s=chain[i],chain[i+1]
    mods.append(r); res.append(roots(r,s)[0])
mods.append(2); res.append(1)
x,M=crt(mods,res); x=int(x); M=int(M)
print("M digits",len(str(M)))
k=0
while True:
    p=mpz(x+k*M); k+=1
    if p<2 or not is_prime(p): continue
    q=p*p-p+R1
    if is_prime(q): break
print("trials",k,"p =",p,"q =",q)
N=p*q; s=p+q; seq=[]; r=N%s; seq.append(int(r))
while r>1:
    r=N%r; seq.append(int(r))
print("residues:",seq)
print("all prime or 1:",all(t==1 or is_prime(t) for t in seq),"count",len(seq))
