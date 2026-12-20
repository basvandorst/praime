from gmpy2 import is_prime, mpz, gcd
from sympy import factorint, isprime
def x(n): return mpz(n-1)**n+n
# claims: n even & n+1 prime => n+1 | x(n); n ≡ 2 mod 3 => 3 | x(n); n=4b^4 => Sophie Germain; n=c^e, e odd>1, rad(e)|c => (n-1)^(n/e)+c divides
ok1=all(x(n)%(n+1)==0 for n in range(4,3000,2) if isprime(n+1))
ok2=all(x(n)%3==0 for n in range(4,3000) if n%3==2)
print('n even, n+1 prime => (n+1)|x(n):',ok1,' n≡2(3)=>3|x(n):',ok2)
for n in [4,64,324,1024]:
    a=mpz(n-1)**(n//4); b=mpz(round((n/4)**0.25))
    f1=a*a+2*b*b+2*a*b; print('n=%d SG factor divides:'%n, x(n)%f1==0, 'factor digits',len(str(f1)))
for n,c,e in [(27,3,3),(729,9,3),(3125,5,5)]:
    f=mpz(n-1)**(n//e)+c; print('n=%d=%d^%d: (n-1)^(n/e)+c divides:'%(n,c,e), x(n)%f==0)
# residue of uncovered n below 400: which n have no small factor from these rules?
unc=[n for n in range(4,400) if not (n%3==2 or (n%2==0 and isprime(n+1)))]
small=[]
for n in unc:
    v=x(n); sf=None
    for p in range(2,2000):
        if v%p==0: sf=p;break
    small.append((n,sf))
print('uncovered n<400:',len(unc),'of',396)
print('those with no prime factor <2000:',[n for n,sf in small if sf is None])
# frequency of n+k | x(n) laws: check which k give a congruence law for prime n+k
import collections
laws=collections.Counter()
for n in range(4,2000):
    v=x(n)
    for k in range(1,8):
        if isprime(n+k) and v%(n+k)==0: laws[(k,n%2)]+=1
print('hits of (n+k)|x(n) with n+k prime, by (k, n parity), n<2000:',dict(laws))
