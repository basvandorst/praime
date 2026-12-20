from sympy import primerange, n_order
L=1
cov={}
ps=[p for p in primerange(7,3000) if p not in (5,)]
import math
for M in [2*3*4*5*7*9*11*13*8]:
    pass
# test: odd n mod L covered by small primes dividing A or B
L=720720*2
covered=set()
for p in ps:
    e=n_order(10,p)
    if L%e: continue
    for r in range(e):
        a=(4*pow(10,r,p)-1)%p; b=(16*pow(10,r,p)-1)%p
        if a==0 or b==0:
            covered |= {n for n in range(r,L,e) if n%2==1} if e<=L else set()
print(len(covered), L//2)
