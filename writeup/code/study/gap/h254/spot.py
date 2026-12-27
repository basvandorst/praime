# Spot check of the two facts item 3 leans on, exact integers.
import math
from sympy import primerange, jacobi_symbol
# (a) section 285's identity, independent h(-q) by counting reduced forms
def h_forms(D):
    n=0; b=D%2
    while b*b <= abs(D)/3:
        a=max(b,1)
        while 4*a*a <= b*b-D:
            if (b*b-D) % (4*a) == 0:
                c=(b*b-D)//(4*a)
                if a<=c and a>=b:
                    n += 1 if (b==0 or a==b or a==c) else 2
            a+=1
        b+=2
    return n
bad=[]
for q in primerange(7,1200):
    if q%4!=3: continue
    F=sum((t*t)//q for t in range(q))
    if F != h_forms(-q) - (q-1)//2 + (q-1)*(2*q-1)//6: bad.append(q)
print('285 identity failures:', len(bad))
# (b) P6 crossover: smallest 10^k with Y^(1/4) > (ln Y)^3
k=8
while 10**(k/4) <= (k*math.log(10))**3: k+=1
print('Y^(1/4) first exceeds (ln Y)^3 at Y = 1e%d' % k)
# (c) and with (ln Y)^1 as the polylog target, where does Y^(1/4) win?
k2=2
while 10**(k2/4) <= k2*math.log(10): k2+=1
print('Y^(1/4) first exceeds (ln Y)^1 at Y = 1e%d' % k2)
