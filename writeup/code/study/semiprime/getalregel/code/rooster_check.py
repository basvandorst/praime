# Is de gevonden wortel-c-relatie (k,m) de kortste vector van het bijbehorende rooster {(m,k): k ≡ s·m mod n}, s² ≡ c?  Gauss-reductie.
import math, random
random.seed(55)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
def sqrt_mod_prime(a,p):
    a%=p
    if a==0: return 0
    if pow(a,(p-1)//2,p)!=1: return None
    for x in range(p):
        if x*x%p==a: return x
def crt(a1,p,a2,q): return (a1*q*pow(q,-1,p)+a2*p*pow(p,-1,q))%(p*q)
def gauss(b1,b2):
    while True:
        if b1[0]**2+b1[1]**2>b2[0]**2+b2[1]**2: b1,b2=b2,b1
        mu=round((b1[0]*b2[0]+b1[1]*b2[1])/(b1[0]**2+b1[1]**2))
        if mu==0: return b1,b2
        b2=(b2[0]-mu*b1[0],b2[1]-mu*b1[1])
Pq=[q for q in primes(300000) if q>20000]
C13=[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9)]
def first_relations(n,kmax):
    inv={c:pow(c%n,-1,n) for c in C13 if math.gcd(c,n)==1}; A={}; out=[]
    for k in range(1,kmax+1):
        r=k*k%n
        for c,ic in inv.items():
            t=r*ic%n
            if t in A: out.append((c,A[t],k))
        A.setdefault(r,k)
        if len(out)>=6: return out
    return out
hits=0; tot=0; ratios=[]
for _ in range(60):
    p=random.choice([3,5,7,11,13]); q=random.choice(Pq); n=p*q; root=math.isqrt(n)
    rels=first_relations(n,4*root)
    for c,m,k in rels[:3]:
        # alle 4 wortels s van c mod n
        sp=sqrt_mod_prime(c,p); sq_=sqrt_mod_prime(c,q)
        if sp is None or sq_ is None: continue
        best=None
        for a in {sp,(-sp)%p}:
            for b in {sq_,(-sq_)%q}:
                s=crt(a,p,b,q); v1,v2=gauss((1,s),(0,n))
                L=min(math.hypot(*v1),math.hypot(*v2))
                best=L if best is None or L<best else best
        tot+=1; ratios.append(math.hypot(m,k)/best)
        if abs(math.hypot(m,k)-best)<1e-9: hits+=1
ratios.sort()
print(f"{tot} relaties: gevonden (m,k) is exact de kortste roostervector in {hits} gevallen ({100*hits/tot:.0f}%); |(m,k)|/λ₁ mediaan {ratios[len(ratios)//2]:.2f}, max {ratios[-1]:.2f}")
print("(Verwacht: niet altijd 100%, want de kortste vector kan negatieve coördinaten hebben of m>k; dan vindt de scan de op één na kortste.)")
