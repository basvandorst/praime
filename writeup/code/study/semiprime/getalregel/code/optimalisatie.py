# Versnellingen van de regel "eerste herhaald kwadraat" (= kleinste k met k^2 - n een kwadraat). Telt STAPPEN (kwadraattests).
import math
def issq(x): 
    if x<0: return False
    r=math.isqrt(x); return r*r==x

def v0(n):  # naief: k vanaf 1, verzameling van resten
    seen=set()
    for k in range(1,n):
        r=k*k%n
        if r in seen: return k,k
        seen.add(r)
def v1(n):  # start bij ceil(sqrt n), stop bij (n+9)/6, geen verzameling nodig
    k=math.isqrt(n); k+= (k*k<n); steps=0
    while 6*k<=n+9:
        steps+=1
        if issq(k*k-n): return k,steps
        k+=1
    return None,steps
def sieve_classes(n,M):
    sq={(x*x)%M for x in range(M)}
    return [k for k in range(M) if ((k*k-n)%M) in sq]
def v2(n,M=16*9*5*7*11):  # restklassen-zeef: alleen k met k^2-n kwadraat mod M
    ok=set(sieve_classes(n,M)); k=math.isqrt(n); k+=(k*k<n); steps=0
    while 6*k<=n+9:
        if k%M in ok:
            steps+=1
            if issq(k*k-n): return k,steps,len(ok)/M
        k+=1
    return None,steps,len(ok)/M
def v3(n):  # "slimme grens": vermenigvuldigers r (Lehman 1974): k net boven sqrt(4rn), venstertje ~ n^(1/6)/(4 sqrt r); eerst kleine delers t/m n^(1/3)
    steps=0; B=math.isqrt(math.isqrt(n))  # ruwe n^(1/3)... neem n^(1/3) exact:
    B=round(n**(1/3))+1
    for d in range(3,B+1,2):
        steps+=1
        if n%d==0: return (d+n//d)//2,steps,'deler<=n^(1/3)'
    for r in range(1,B+1):
        lo=math.isqrt(4*r*n); lo+=(lo*lo<4*r*n)
        hi=math.isqrt(4*r*n + math.isqrt(n)//(4*r)*0 + (n**(1/6)/(4*math.sqrt(r))*2*math.sqrt(4*r*n)).__int__()+1)  # venster via (lo+w)^2 ≈ 4rn + 2w sqrt(4rn)
        for k in range(lo,hi+1):
            steps+=1
            if issq(k*k-4*r*n):
                b=math.isqrt(k*k-4*r*n); g=math.gcd(k-b,n)
                if 1<g<n: return (g+n//g)//2,steps,f'r={r}'
    return None,steps,'niets'

tests=[77,69,187,201,267,287,2669,10403,1022117,3000009,999999937*3 if False else 2999999*3, 1000003*1000033]
print(f"{'n':>14} {'f':>8} | {'v0 naief':>9} {'v1 grenzen':>10} {'v2 zeef':>8} {'dichtheid':>9} | {'v3 r-venster':>12} {'via':>14}")
for n in tests:
    f0,s0=v0(n) if n<5_000_000 else (None,None)
    f1,s1=v1(n) if n<2_000_000_000 else (None,None)
    f2,s2,dens=v2(n) if n<2_000_000_000 else (None,None,None)
    f3,s3,how=v3(n)
    f=f1 or f3
    print(f"{n:>14} {f:>8} | {str(s0):>9} {str(s1):>10} {str(s2):>8} {('%.3f'%dens) if dens else '':>9} | {s3:>12} {how:>14}   controle: {f0}/{f1}/{f2}/{f3}")
