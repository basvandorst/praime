from gmpy2 import is_prime, mpz, iroot
from sympy import primerange
import time
t=time.time()
fy={3: 8, 2: 12, 7: 5, 37: 1, 1063: 1, 13: 2, 19: 2, 31: 2, 43: 1, 79: 1, 103: 1, 523: 1}
y=1
for p,e in fy.items(): y*=p**e
divs=[1]
for p,e in fy.items():
    divs=[d*p**k for d in divs for k in range(e+1)]
print('divs',len(divs),round(time.time()-t,1),flush=True)
atoms=set()
for d in divs:
    p=d-1
    if p<2 or not is_prime(p): continue
    D=p*p*p+1
    if y%D==0: atoms.add((p,1,D))
print('e=1 atoms',len(atoms),round(time.time()-t,1),flush=True)
e=2
while True:
    r,_=iroot(mpz(y),3*e)
    if r<2: break
    for p in primerange(2,int(r)+2):
        D=sum(p**(3*i) for i in range(e+1))
        if y%D==0: atoms.add((p,e,D))
    e+=1
atoms=sorted(atoms)
print('atoms',len(atoms),atoms,round(time.time()-t,1),flush=True)
sols=[]
def rec(i,rem,x,used):
    if rem==1: sols.append(x);return
    for j in range(i,len(atoms)):
        p,e,D=atoms[j]
        if p in used or rem%D: continue
        rec(j+1,rem//D,x*p**e,used|{p})
rec(0,y,1,frozenset())
print('exact number of x with sigma3(x)=y:',len(sols),sorted(sols),round(time.time()-t,1))
