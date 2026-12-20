from sympy import primerange
from sympy.ntheory.modular import crt
ps=list(primerange(2,200)); mods=[];res=[]
for i,p in enumerate(ps):
    j=i%3
    if p==2: j=0
    mods.append(p); res.append((-j)%p)
n=int(crt(mods,res)[0])
print('n=',n,len(str(n)),'digits')
used=set(p for p in ps for j in range(3) if (n+j)%p==0)
print('all primes 2..199 divide the trio:',used==set(ps), 'count',len(ps))
