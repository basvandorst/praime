from math import isqrt
from sympy import divisor_count, primerange
# contrast 1: Legendre valuations ARE polylog in unit cost (geometric denominators only)
bad=0
for q in list(primerange(2,30)):
    for N in (100,1000,5000):
        s=0; pw=q
        while pw<=N: s+=N//pw; pw*=q
        # exact v_q(N!) by direct count
        t=sum(1 for n in range(1,N+1) for _ in iter(()) )  # placeholder
        v=0
        for n in range(1,N+1):
            m=n
            while m%q==0: v+=1; m//=q
        if v!=s: bad+=1
print("Legendre v_q(N!) = sum_i floor(N/q^i) failures:",bad,"(O(log N) terms, geometric denominators)")
# contrast 2: the free bit of D
D=0; bad2=0
for Y in range(1,20001):
    D+=divisor_count(Y)
    if D%2 != isqrt(Y)%2: bad2+=1
print("D(Y) = floor(sqrt Y) mod 2 failures:",bad2,"of 20000")
