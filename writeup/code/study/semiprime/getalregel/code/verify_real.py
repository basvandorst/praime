from math import isqrt, gcd
P=[(15,4),(21,5),(39,8),(55,8),(57,11),(33,7),(35,6),(51,10),(65,9),(77,9),(85,11),(91,10),(95,12),(115,14),(119,12)]
def csq(n): r=isqrt(n); return r+(r*r<n)
def issq(m): return m>=0 and isqrt(m)**2==m
# F1: Fermat as explicit formula: y = ceil(sqrt n) + sum_{j>=0} prod_{i<=j} [ (ceil(sqrt n)+i)^2 - n not square ]
def F1(n):
    a0=csq(n); s=0; prod=1
    for j in range(0,n):  # finite sum, terminates since (n+1)/2 always works
        prod*= 0 if issq((a0+j)**2-n) else 1
        s+=prod
        if prod==0: break
    return a0+s
# F2: half sum of nontrivial divisors via mod (no primes)
def F2(n): return sum(d for d in range(2,n) if n%d==0)//2
# F3: via coprimality count
def F3(n): return (n+1-sum(1 for k in range(1,n+1) if gcd(k,n)==1))//2
# F4: ceil( (#k<=n with gcd>1)/2 )
def F4(n): c=sum(1 for k in range(1,n+1) if gcd(k,n)>1); return (c+1)//2
# F5: unique a in [ceil sqrt n, (n-1)/2) with a^2-n square  -> min
def F5(n): return min(a for a in range(csq(n),(n+1)//2) if issq(a*a-n))
# F6: accidental from enum: ceil(sqrt(60*(n mod 16))) mod 13
def F6(n): return csq(60*(n%16))%13
for name,f in [('F1 Fermat-som',F1),('F2 halve delersom',F2),('F3 totient/gcd',F3),('F4 ceil gcd-telling',F4),('F5 min a: a^2-n kwadraat',F5),('F6 toeval csqrt(60(n%16))%13',F6)]:
    r=[f(n) for n,_ in P]; ok5=all(f(n)==y for n,y in P[:5]); hold=sum(f(n)==y for n,y in P[5:])
    print(f"{name:32s} data5 {'OK' if ok5 else 'FAIL'}  holdout {hold}/10  values {r}")
