#!/usr/bin/env python3
"""Dieper nadenken: formules rechtstreeks in n (6 dec 2026)."""
import math, itertools
PAREN = [(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
def is_sq(x): return x>=0 and math.isqrt(x)**2==x
def sigma(n):
    s=0
    for d in range(1, math.isqrt(n)+1):
        if n%d==0:
            s+=d
            if d*d!=n: s+=n//d
    return s
def phi(n):
    r=n; x=n; p=2
    while p*p<=x:
        if x%p==0:
            while x%p==0: x//=p
            r-=r//p
        p+=1
    if x>1: r-=r//x
    return r

def fermat_eerste(n):
    """Eerste a > sqrt n met a^2 - n kwadraat; geeft (a, c)."""
    m=math.isqrt(n); a=m+1
    while not is_sq(a*a-n): a+=1
    return a, math.isqrt(a*a-n)

def D1(n):  # eerste Fermat-treffer + ggd met sqrt n
    m=math.isqrt(n); a,c=fermat_eerste(n); g=math.gcd(a-c, m)
    return (g + m//g)//2, (a,c,a-c,g)
def D2(n):  # totiënt van n
    m=math.isqrt(n); return (m + 1 - phi(n)//m)//2
def D3(n):  # sigma van n: 2f is wortel van s^2 + (m+1)s + (m^2-m+1-sigma(n)) = 0
    m=math.isqrt(n); S=sigma(n); disc=(m+1)**2 - 4*(m*m-m+1-S)
    s=(-(m+1)+math.isqrt(disc))//2; return s//2, disc
def D4(n):  # sigma van sqrt n
    m=math.isqrt(n); return (sigma(m)-m-1)//2
def D5(n):  # totiënt van sqrt n
    m=math.isqrt(n); return (m+1-phi(m))//2
def D6(n):  # aantal x in [0,n) met x^2 ≡ x (idempotenten) ... ter controle: altijd 4
    return sum(1 for x in range(n) if (x*x-x)%n==0) if n<5000 else None

print("== vijf paren ==")
print(f"{'n':>5} {'f':>2} | D1 (a,c,a-c,ggd) | D2 phi(n) | D3 sigma(n) (disc) | D4 sigma(√n) | D5 phi(√n)")
for n,f in PAREN:
    d1,info=D1(n); d3,disc=D3(n)
    print(f"{n:>5} {f:>2} | {d1} {info} | {D2(n)} | {d3} ({disc}={math.isqrt(disc)}^2) | {D4(n)} | {D5(n)}")

print("\n== controleset: (pq)^2, p<q priem < 60 ==")
primes=[p for p in range(3,60) if all(p%d for d in range(2,int(p**.5)+1))]
tot=0; goed=[0]*5; eerste_is_p2q2=0
for p,q in itertools.combinations(primes,2):
    n=(p*q)**2; f=(p+q)//2; tot+=1
    r=[D1(n)[0], D2(n), D3(n)[0], D4(n), D5(n)]
    for i,v in enumerate(r): goed[i]+= v==f
    a,c=fermat_eerste(n); eerste_is_p2q2 += (a-c == p*p)
print("aantal:",tot," goed D1..D5:",goed)
print("eerste Fermat-treffer heeft a-c = p^2 (dus a=(p^2+q^2)/2):", eerste_is_p2q2, "van", tot, "; anders a-c = q (precies wanneer q > p^2)")
print("stappen eerste Fermat-treffer op n t.o.v. sqrt(n): a - m = min(q(p^2+1)/2, (p^2+q^2)/2) - pq")
