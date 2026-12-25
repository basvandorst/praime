# Step 1 checks (brute force, plain integers + sympy)
import sympy, random, subprocess
from math import isqrt
def D(Y): return sum(Y//a for a in range(1,Y+1))
def V(x):  # #{u<v, uv<=x, gcd=1}
    from math import gcd
    return sum(1 for u in range(1,isqrt(x)+1) for v in range(u+1,x//u+1) if gcd(u,v)==1)
def Gd(Z): # #{a<b, m: a b m^2 <= Z}
    c=0; m=1
    while m*m<=Z:
        Y=Z//(m*m); c+=sum(Y//a - a for a in range(1,isqrt(Y)+1) if Y//a>a); m+=1
    return c
rng=random.Random(7); bad=0
for _ in range(60):
    p=rng.randint(50,3000); h=rng.randint(1,60)
    W=range(p+1,p+h+1)
    # (a) D difference = sum d(n)
    if D(p+h)-D(p)!=sum(sympy.divisor_count(n) for n in W): bad+=1
    # (b) V difference = sum 2^(omega-1)
    if V(p+h)-V(p)!=sum(2**(len(sympy.factorint(n))-1) for n in W): bad+=1
    # (c) mod 2 = number of prime powers in window
    pp=sum(1 for n in W if len(sympy.factorint(n))==1)
    if (V(p+h)-V(p)-pp)%2: bad+=1
    # (d) G difference = sum over n in window of r(n) = #{a<b,m: a b m^2 = n}
    r=lambda n: sum(1 for m in range(1,isqrt(n)+1) if n%(m*m)==0 for a in sympy.divisors(n//(m*m)) if a*a<n//(m*m))
    if Gd(p+h)-Gd(p)!=sum(r(n) for n in W): bad+=1
print("identity failures (a-d, 60 random windows):",bad)
# (e) real engine: parity(p+h) xor parity(p) = #primes in (p,p+h] mod 2
def par(y): return int(subprocess.run(["../gapB/parity","pi",str(y)],capture_output=True,text=True).stdout.split("mod 2 =")[1].split()[0])
bad=0
for _ in range(40):
    p=rng.randint(10**9,10**10); h=rng.randint(1,400)
    if (par(p+h)^par(p))!=(sympy.primepi(p+h)-sympy.primepi(p))%2 if False else (par(p+h)^par(p))!=sum(1 for n in range(p+1,p+h+1) if sympy.isprime(n))%2: bad+=1
print("engine window parity failures (40 windows near 1e9-1e10):",bad)
