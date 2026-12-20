from gmpy2 import mpz, gcd, is_prime, next_prime
from sympy import factorint, primerange
cases={2243399:9421474973858971,2334547:981019829181313,2743723:1084034372016667,3932207:2226564390248467,4623107:6924890617423897,4716343:7207021062122857,5482423:5410253348534449,5993411:6465775790448577,6490151:68237738995819297}
for p,g in cases.items():
    for q in factorint(g):
        k=(q-1)//(2*p)
        print(p,q,(q-1)%(6*p)==0,'k=',k,'q mod 8=',q%8,'rule ok' if (q%8==1)==(k%2==0) else 'RULE FAIL')
bad=0;n=0
for p in primerange(3,4000):
    g=int(gcd(mpz(2)**p+1,mpz(3)**p+1))
    if g==1: continue
    for q in factorint(g):
        n+=1;k=(q-1)//(2*p)
        if (q-1)%(6*p)!=0 or ((q%8==1)!=(k%2==0)): bad+=1;print('BAD',p,q)
print('prime factors checked',n,'violations',bad)
