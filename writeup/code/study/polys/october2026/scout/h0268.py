import gmpy2
from sympy import primorial, isprime
a=224584605939537911; d=81292139*primorial(9)
print(primorial(9), all(isprime(a+k*d) for k in range(27)), isprime(a-d), isprime(a+27*d))
