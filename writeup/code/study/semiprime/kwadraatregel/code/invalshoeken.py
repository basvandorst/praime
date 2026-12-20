#!/usr/bin/env python3
"""Nieuwe invalshoeken op 225->4 ... 8281->10, elk numeriek getoetst (6 dec 2026)."""
import math, itertools
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
def is_sq(x): return x>=0 and math.isqrt(x)**2==x
def m_(n): return math.isqrt(n)

# 1. Roosterpunten op de hyperbool f^2 - b^2 = sqrt(n)  (de puzzel = het niet-triviale roosterpunt)
def hyperbool(n):
    m=m_(n); pts=[]
    for b in range(0, (m+1)//2+1):
        if is_sq(m+b*b): pts.append((math.isqrt(m+b*b), b))
    return pts
# 2. sqrt(n) als som van >= 2 opeenvolgende oneven getallen; f = (laatste+1)/2
def oneven_sommen(n):
    m=m_(n); out=[]
    for start in range(1, m, 2):
        s=0; k=start
        while s<m: s+=k; k+=2
        if s==m and k-2>start: out.append((start, k-2))
    return out
# 3. Pythagoras: sqrt(n) als rechthoekszijde; primitieve driehoek met kleinste schuine zijde
def pyth(n):
    m=m_(n); res=[]
    for c in range(1, m*m):
        if is_sq(m*m+c*c):
            a=math.isqrt(m*m+c*c); res.append((c,a,math.gcd(math.gcd(m,c),a)))
    return res
# 4. Gemiddelden: n^(1/4) = GM(p,q), f = AM(p,q), sqrt(n)/f = HM(p,q)
# 5. n = (f^2 - b^2)^2 met f-b >= 2: uniek oplosbaar
def quartic(n):
    return [(f,b) for f in range(1, m_(n)) for b in range(0, f-1) if (f*f-b*b)**2==n]
# 6. Roostertelling in n x n: C = #{(x,y) in [1,n]^2 : n | xy} = sum_{d|n} d*phi(n/d); f = (9 sqrt n + 4 - C/sqrt n)/12
def phi(x):
    r=x; y=x; p=2
    while p*p<=y:
        if y%p==0:
            while y%p==0: y//=p
            r-=r//p
        p+=1
    if y>1: r-=r//y
    return r
def C(n): return sum(d*phi(n//d) for d in range(1,n+1) if n%d==0)
def C_bruut(n): return sum(1 for x in range(1,n+1) for y in range(1,n+1) if (x*y)%n==0)

for n,f in PAREN:
    m=m_(n)
    H=hyperbool(n); O=oneven_sommen(n); P=pyth(n); Q=quartic(n)
    prim=[t for t in P if t[2]==1]; a=min(prim)[1]  # kleinste primitieve schuine zijde
    fp=math.isqrt((a+m)//2)
    Cn=C(n); f6=(9*m+4-Cn//m)//12
    print(f"n={n:>5} f={f:>2} | hyperbool f²-b²=√n: {H} | oneven sommen: {O} -> f={(O[0][1]+1)//2} | "
          f"pyth primitief kleinste schuine zijde a={a} -> f=√((a+√n)/2)={fp} | quartic (f,b): {Q} | "
          f"HM=√n/f={m/f:.3f} GM=n^¼={n**.25:.3f} | C(n)={Cn}, f={f6}")
print("C bruut = formule?", all(C(n)==C_bruut(n) for n,_ in PAREN[:2]))
# controle op alle (pq)^2 met p<q priem < 40
primes=[p for p in range(3,40) if all(p%d for d in range(2,int(p**.5)+1))]
ok=[0]*5; tot=0
for p,q in itertools.combinations(primes,2):
    n=(p*q)**2; f=(p+q)//2; m=p*q; tot+=1
    ok[0]+= [t for t in hyperbool(n) if t[0]-t[1]>=2]==[(f,(q-p)//2)]
    O=oneven_sommen(n); ok[1]+= len(O)==1 and (O[0][1]+1)//2==f
    prim=[t for t in pyth(n) if t[2]==1]; a=min(prim)[1]; ok[2]+= math.isqrt((a+m)//2)==f and is_sq((a+m)//2)
    ok[3]+= quartic(n)==[(f,(q-p)//2)]
    ok[4]+= (9*m+4-C(n)//m)//12==f
print("controleset",tot,"-> hyperbool uniek:",ok[0],"oneven-som uniek:",ok[1],"pyth primitief:",ok[2],"quartic uniek:",ok[3],"roostertelling:",ok[4])
