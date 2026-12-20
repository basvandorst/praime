import gmpy2
from gmpy2 import mpz, isqrt
g,K,b=2,55,3923
tb=mpz(10)**b
D=(1+4*K*10**g)*tb*tb
p=(tb+isqrt(D))//2
while p*p-K*mpz(10)**(g+2*b)-p*tb<0: p+=1
Bv=p*p-K*mpz(10)**(g+2*b)-p*tb
s=str(p); s2=str(p*p)
print(len(s), 0<=Bv<tb, s in s2, s2.find(s), s2[:6], s[:20], s[-10:])
print('bpsw',gmpy2.is_bpsw_prp(p), 'mr25', gmpy2.is_prime(p,25))
