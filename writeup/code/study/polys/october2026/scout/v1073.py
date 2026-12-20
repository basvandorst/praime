from sympy import primerange
from gmpy2 import is_square, mpz
import math
prev=None;hits=[]
for q in primerange(2,1000003):
    if prev is not None and is_square(mpz(prev)*q-1): hits.append((prev,q))
    prev=q
print('consecutive-prime solutions p<1e6:',hits)
# gap bound: g >= 2*sqrt(p-1)+1 ; max gap below 2^64 is 1550
p=1
while 2*math.sqrt(p-1)+1<=1550: p+=1
print('smallest p with 2*sqrt(p-1)+1 > 1550:',p)
