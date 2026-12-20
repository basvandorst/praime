from sympy import isprime, primerange, primepi
from fractions import Fraction as F
import math, time
t0=time.time()
print("== 1190: largest 10-digit prime and Friedman check")
print("9999999967 prime:", isprime(9999999967), "next lower primes:", [p for p in range(9999999967,9999999900,-1) if isprime(p)][:3])
val = ((9*9+9)//9)**((9*9+9)//9) - 6*7 + 9
print("((9*9+9)/9)^((9*9+9)/9) - 6*7 + 9 =", val, val==9999999967)
print("largest 9/8/7-digit primes:", [max(p for p in range(10**k-200,10**k) if isprime(p)) for k in (7,8,9)])

print("\n== 1217: polynomial of the half-gap h=(p(n+1)-p(n))/2")
euler = lambda h: h*h+h+41
quint = lambda x: (x**5-133*x**4+6729*x**3-158379*x**2+1720294*x-6823316)//4
def sext(x):
    v = F(x**6,72)-F(5*x**5,24)-F(1493*x**4,72)+F(1027*x**3,8)+F(100471*x**2,18)-F(11971*x,6)-57347
    assert v.denominator==1; return int(v)
print("quintic primes x=0..56:", all(isprime(quint(x)) for x in range(57)), "x=57:", isprime(quint(57)), "x=-1:", isprime(quint(-1)))
print("sextic primes x=-42..15:", all(isprime(sext(x)) for x in range(-42,16)), "x=16:", isprime(sext(16)), "x=-43:", isprime(sext(-43)))
for name, Q, H in (("euler", euler, 40), ("quintic", quint, 57), ("sextic h->S(h-43)", lambda h: sext(h-43), 58)):
    ok = [h for h in range(1, H) if isprime(abs(Q(h)))]
    print(name, "prime for h=1..", max(ok) if ok and ok==list(range(1,max(ok)+1)) else ok[:5], "; first failing h:", next(h for h in range(1,200) if not isprime(abs(Q(h)))))
ps = list(primerange(2, 1_500_000))
gaps = [ps[i+1]-ps[i] for i in range(len(ps)-1)]
for name, Q in (("euler", euler), ("quintic", quint), ("sextic", lambda h: sext(h-43))):
    distinct=set(); n=1
    while n < len(gaps):
        g = gaps[n]
        if g % 2 or not isprime(abs(Q(g//2))): break
        distinct.add(abs(Q(g//2))); n += 1
    print(f"{name}: f(n) prime for n=2..{n} (count {n-1}), distinct primes {len(distinct)}, breaks at p(n)={ps[n]} gap {gaps[n]}")

print("\n== 1204: fraction of primes p<n with 2n-p prime")
N=600000
sieve = bytearray([1])*(N+1); sieve[0]=sieve[1]=0
for i in range(2,int(N**0.5)+1):
    if sieve[i]: sieve[i*i::i]=bytearray(len(sieve[i*i::i]))
def frac(n):
    ps=[p for p in range(2,n) if sieve[p]]
    c=sum(1 for p in ps if sieve[2*n-p])
    return c, len(ps), c/len(ps)
for n in (15,105,1155,15015,45045,75075,105105,255255):
    print(n, frac(n))

print("\n== 1169: distinct primes of record polynomials; Rotondo n^2+163 structure")
rot = lambda n: (n*n-76*n+1607)//4 if n%2 else n*n-76*n+1607
print("Rotondo n=0..77 all prime:", all(isprime(rot(n)) for n in range(78)), "n=78:", isprime(rot(78)), "n=-1:", isprime(rot(-1)), "distinct:", len({rot(n) for n in range(78)}))
print("(n-38)^2+163 == n^2-76n+1607:", all((n-38)**2+163 == n*n-76*n+1607 for n in range(100)))
kt = lambda x: -66*x**3+3845*x**2-60897*x+251831
dlq = lambda x: int(F(3,4)*x**4+F(1,2)*x**3-F(4323,4)*x**2+F(34415,2)*x-62099)
print("KT distinct primes x=0..45:", len({abs(kt(x)) for x in range(46)}), all(isprime(abs(kt(x))) for x in range(46)))
print("DL quartic distinct x=-16..32:", len({abs(dlq(x)) for x in range(-16,33)}), all(isprime(abs(dlq(x))) for x in range(-16,33)))
print("quintic distinct:", len({quint(x) for x in range(57)}), "sextic distinct:", len({sext(x) for x in range(-42,16)}))
ruby = lambda n: abs(9*n*n-423*n+3167)
print("9n^2-423n+3167 (Ruby at odd n): run from 0:", next(n for n in range(0,200) if not isprime(ruby(n))), "distinct in 0..47:", len({ruby(n) for n in range(48)}))
print("Rebert f4 with -2358 (typo check): ", all(isprime(abs(36*n*n-2358*n+36809)) for n in range(45)))
for name,Q in (("quintic",quint),("sextic",sext),("KT",kt)):
    for d in (1,2,4,8,16,32,64,4608):
        evens=[]
        for j in range(-50,60):
            v=F(d)*F(Q(j)) if False else None
        # strange rule: P(n)=d*Q((n-1)/2); even n=2j -> d*Q(j-1/2)
        def Qhalf(j):
            x=F(2*j-1,2)
            if name=="quintic": return (x**5-133*x**4+6729*x**3-158379*x**2+1720294*x-6823316)/4
            if name=="sextic": return x**6/72-F(5,24)*x**5-F(1493,72)*x**4+F(1027,8)*x**3+F(100471,18)*x**2-F(11971,6)*x-57347
            return -66*x**3+3845*x**2-60897*x+251831
        vals=[d*Qhalf(j) for j in range(-45,60)]
        if all(v.denominator==1 for v in vals):
            pr=[j for j,v in zip(range(-45,60),vals) if isprime(abs(int(v)))]
            print(name,"d=",d,"even-slot integer; prime count j in -45..59:",len(pr), pr[:12])
            break

print("\n== 1201: halves of ceil(1.5n^2+15)")
A=lambda m: 6*m*m+15; B=lambda m: 6*m*m+6*m+17
print("A(m)+-2 prime for m=0..:", next(m for m in range(0,100) if not (isprime(A(m)-2) and isprime(A(m)+2))), "B prime m=0..:", next(m for m in range(0,100) if not isprime(B(m))))
f=lambda n: math.ceil(1.5*n*n+15)
good=lambda n: isprime(f(n)) if n%2 else (isprime(f(n)-2) and isprime(f(n)+2))
print("run n=0..:", next(n for n in range(0,100) if not good(n)))

print("\n== 1223: q | p^(q-1)+q-1 when p!=q (Fermat)")
print(all((p**(q-1)+q-1)%q==0 for p in primerange(2,60) for q in primerange(2,60) if p!=q))
print("p^(p-1)+p-1 prime for p<=200:", [p for p in primerange(2,200) if isprime(p**(p-1)+p-1)])
print("elapsed", time.time()-t0)
