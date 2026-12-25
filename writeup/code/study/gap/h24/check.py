# second check: plain sympy chain of next primes must reproduce the locator's end points
import sympy
p=sympy.nextprime(10**12)
for _ in range(199): p=sympy.nextprime(p)
print("1e12 chain end", p, p==1000000005727)
q=sympy.nextprime(10**14)
for _ in range(99): q=sympy.nextprime(q)
print("1e14 chain end", q, q==100000000003789)
# wheel density check: z-rough integers in (nextprime(1e12), end] vs s_z
import math
for z in (31,211,1000,10000):
    pr=list(sympy.primerange(2,z+1)); sz=1.0
    for l in pr: sz*=1-1/l
    a=sympy.nextprime(10**12); b=1000000005727
    cnt=sum(1 for n in range(a+1,b+1) if all(n%l for l in pr))
    print(f"z={z} rough in (a,b]: {cnt}  s_z*(b-a)={sz*(b-a):.1f}")
