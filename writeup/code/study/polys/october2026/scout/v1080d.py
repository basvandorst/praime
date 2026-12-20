from sympy import factorint, isprime
from gmpy2 import mpz, iroot, is_prime
from math import prod
import time, itertools
t=time.time()
blocks=[2,3,7**2,17,37,  3,31,3137]
def sig3(pe):
    (p,e),=factorint(pe).items(); return sum(p**(3*i) for i in range(e+1))
fy={}
for b in blocks:
    for p,e in factorint(sig3(b)).items(): fy[p]=fy.get(p,0)+e
y=prod(p**e for p,e in fy.items())
nd=prod(e+1 for e in fy.values())
print('y=',y,'factorization',fy,'divisor count',nd)
# enumerate divisors iteratively with gmpy2
items=list(fy.items())
divs=[mpz(1)]
for p,e in items:
    divs=[d*p**k for d in divs for k in range(e+1)]
print('divisors built',len(divs),round(time.time()-t,1))
atoms=[]
for D in divs:
    if D==1: continue
    e=1
    while True:
        r,ok=iroot(D,3*e)
        if r<2: break
        for c in (r-1,r,r+1):
            if c>=2 and is_prime(c) and sum(c**(3*i) for i in range(e+1))==D: atoms.append((int(c),e,int(D)))
        e+=1
atoms=sorted(set(atoms))
print('atoms',len(atoms),atoms[:30],round(time.time()-t,1))
sols=[]
def rec(i,rem,x,used):
    if rem==1: sols.append(x);return
    for j in range(i,len(atoms)):
        p,e,D=atoms[j]
        if p in used or rem%D: continue
        rec(j+1,rem//D,x*p**e,used|{p})
rec(0,int(y),1,frozenset())
print('exact number of x with sigma3(x)=y:',len(sols),sorted(sols),round(time.time()-t,1))
