import time
from gmpy2 import mpz, is_prime, gcd, isqrt
from sympy import factorint, primerange, divisor_sigma
def sad_brute(n):
    return sum(d for d in range(2,n) if n%d and ((d%2==1 and ((2*n-1)%d==0 or (2*n+1)%d==0)) or (d%2==0 and (2*n)%d==0)))
def sad_formula(p): return int(divisor_sigma(2*p-1)+divisor_sigma(2*p+1)-4*p)
from sympy import primerange
ok=all(sad_brute(p)==sad_formula(p) for p in primerange(3,1500))
print('SAD formula matches brute force for odd primes <1500:',ok)
P0=64938795534113; print('Vantieghem example Q=',sad_formula(P0),'ratio',sad_formula(P0)/P0)
Pv=3886751667861900743541032780064866451044590313
fx=factorint(2*Pv+1); Qv=int(divisor_sigma(2*Pv-1)+sum(0 for _ in [0]))
def sigma_from_factors(f):
    r=1
    for p,e in f.items(): r*=(p**(e+1)-1)//(p-1)
    return r
x=isqrt(mpz(2*Pv-1)); fxx={p:2*e for p,e in factorint(int(x)).items()}
Qv=sigma_from_factors(fxx)+sigma_from_factors(fx)-4*Pv
print('van Delden: 2P+1 factors',fx,'Q prime',is_prime(Qv),'Q/P=%.10f'%(Qv/Pv))
# construction
Mprimes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47]
exps={3:3,5:2,7:2}
M=mpz(1); fM={}
for p in Mprimes:
    e=exps.get(p,1); M*=mpz(p)**e; fM[p]=e
A1min=1.0
for p,e in fM.items(): A1min*=sum(p**-k for k in range(2*e+1))
print('M digits',len(str(M)),'guaranteed sigma(x^2)/x^2 >= %.4f -> ratio >= %.4f'%(A1min,2*A1min-2))
small=list(primerange(3,20000))
prim=mpz(1)
for p in small: prim*=p
t0=time.time(); best=None; tried=0; passP=0; passC=0
t=1
while time.time()-t0<40:
    t+=2; tried+=1
    x=M*t
    P=(x*x+1)//2
    if not is_prime(P): continue
    passP+=1
    y=x*x+2
    g=gcd(y,prim)
    f={}
    rem=y
    for p in factorint(int(g)):
        while rem%p==0: rem//=p; f[p]=f.get(p,0)+1
    if rem>1:
        if not is_prime(rem): continue
        f[int(rem)]=1
    passC+=1
    fxt=dict(fM)
    for p,e in factorint(t).items(): fxt[p]=fxt.get(p,0)+e
    fx2={p:2*e for p,e in fxt.items()}
    Q=sigma_from_factors(fx2)+sigma_from_factors(f)-4*P
    if is_prime(Q):
        r=Q/P
        if best is None or r>best[0]:
            best=(r,t,P,Q,f,fxt); print('HIT t=%d ratio=%.6f P digits %d'%(t,r,len(str(P))))
print('tried',tried,'P prime',passP,'cofactor prime',passC,'time',round(time.time()-t0,1))
if best:
    r,t,P,Q,f,fxt=best
    print('BEST ratio %.10f'%r); print('t',t,'x factors',fxt); print('P =',P); print('Q =',Q); print('2P+1 factors',f)
    print('check P prime',is_prime(P),'Q prime',is_prime(Q),'2P-1 square',isqrt(2*P-1)**2==2*P-1)
