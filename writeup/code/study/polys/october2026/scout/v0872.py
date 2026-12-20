import gmpy2, time
from gmpy2 import mpz, is_prime, isqrt, gcd
from sympy import factorint
def inseq(n):
    f=factorint(int(n)); sq=[p for p,e in f.items() if e==2]; 
    if len(sq)!=1 or any(e>2 for e in f.values()): return False
    p=sq[0]; return all(q<p for q in f if q!=p)
# x^2 - 2 y^2 = -1, x,y both prime -> (x^2, 2y^2) consecutive in A229027
x,y=1,1; idx=1
hits=[]
while idx<=200:
    x,y=3*x+4*y,2*x+3*y; idx+=2
    if is_prime(x) and is_prime(y): hits.append((idx,x,y))
for idx,x,y in hits:
    print("index",idx,"x digits",len(str(x)),"pair",str(x*x)[:30],"...", "check small" , (inseq(x*x) and inseq(2*y*y)) if x<10**12 else "n/a")
print("Emmanuel's champion has 60 digits; Jarek's construction >10^1000 needs 4 primes; this needs 2.")
