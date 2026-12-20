import time
from gmpy2 import mpz, next_prime, is_prime, primorial
from sympy import primerange, prime
T0=time.time()
bad=[];last=0
for n in range(1,500):
    P=primorial(n)
    F=next_prime(P+1)-P
    if not is_prime(F): bad.append(n)
    last=n
    if time.time()-T0>40: break
print("Fortunate F(n)=nextprime(n#+1)-n# prime for all n=1..%d; failures: %s"%(last,bad))
print("sample:",[int(next_prime(primorial(n)+1)-primorial(n)) for n in range(1,30)])
# Rebert's expression check: 135858383+n# prime for 13<=n<=66
print("Rebert run:",[n for n in range(13,68) if not is_prime(mpz(135858383)+primorial(n))])
