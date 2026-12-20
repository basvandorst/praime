from sympy import factorint, divisors, isprime, integer_nthroot
from math import prod
import time
t=time.time()
y1=7401260364550416; y2=25751423829890304
y=y1*y2
f={}
for part in (184926,194315,291741,295301):
    pass
# factor y via its sigma3 building blocks
blocks=[2,3,7**2,17,37,  3,31,3137]
def sig3(pe):
    fp=factorint(pe); (p,e),=fp.items()
    return sum(p**(3*i) for i in range(e+1))
fy={}
for b in blocks:
    for p,e in factorint(sig3(b)).items(): fy[p]=fy.get(p,0)+e
assert prod(p**e for p,e in fy.items())==y
divs=divisors(prod(p**e for p,e in fy.items()))
print('y=',y,'divisors',len(divs),'time',round(time.time()-t,1))
atoms=[]
for D in divs:
    if D==1: continue
    e=1
    while True:
        r,ok=integer_nthroot(D,3*e)
        if r<2: break
        for c in (r-1,r,r+1):
            if c>=2 and isprime(c) and sum(c**(3*i) for i in range(e+1))==D:
                atoms.append((c,e,D))
        e+=1
atoms.sort()
print('atoms (p,e,sigma3):',len(atoms))
sols=[]
def rec(i,rem,x,used):
    if rem==1: sols.append(x);return
    for j in range(i,len(atoms)):
        p,e,D=atoms[j]
        if p in used or rem%D: continue
        rec(j+1,rem//D,x*p**e,used|{p})
rec(0,y,1,frozenset())
print('exact number of x with sigma3(x)=y:',len(sols),sorted(sols),'time',round(time.time()-t,1))
