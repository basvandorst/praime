# Relaties k^2 ≡ c·m^2 (mod n) voor kleine c; twee relaties met dezelfde c combineren tot (k1 m2)^2 ≡ (k2 m1)^2 -> ggd.
import math, random
random.seed(5)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
def isprime(x): return x>1 and all(x%d for d in range(2,math.isqrt(x)+1))
C=[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9)]
def wortelc(n,kmax):
    inv={c:pow(c%n,-1,n) for c in C if math.gcd(c,n)==1}
    A={}; rels={c:[] for c in inv}
    for k in range(1,kmax+1):
        r=k*k%n
        if r in A:
            m=A[r]
            for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                if 1<g<n: return k,1,g
        for c,ic in inv.items():
            t=r*ic%n
            if t in A:
                m=A[t]  # k^2 ≡ c m^2
                for (k2,m2) in rels[c]:
                    g=math.gcd(k*m2-k2*m,n)
                    if 1<g<n: return k,c,g
                rels[c].append((k,m))
        A.setdefault(r,k)
    return None
# moeilijke gevallen: q ≡ 3 mod 4 en (q-1)/2 priem, p klein
Pq=[q for q in primes(200000) if q>10000 and q%4==3 and isprime((q-1)//2)]
print(len(Pq),"'moeilijke' q (q≡3 mod 4, (q−1)/2 priem) tussen 1e4 en 2e5")
rows=[]; ok=0; N=60
for _ in range(N):
    p=random.choice([3,5,7,11,13]); q=random.choice(Pq); n=p*q; root=math.isqrt(n); f=(p+q)//2
    res=wortelc(n,30*root)
    if res: ok+=1; rows.append((n,p,q,root,f-root,res[0],res[1]))
    else: rows.append((n,p,q,root,f-root,None,None))
ratios=sorted(r[5]/r[3] for r in rows if r[5])
print(f"gelukt {ok}/{N} binnen 30·√n;  k/√n mediaan {ratios[len(ratios)//2]:.2f}, 90% {ratios[int(.9*len(ratios))]:.2f}, max {ratios[-1]:.2f}")
print("voorbeelden (n,p,q,√n,Fermat-stappen,k,c):")
for r in rows[:12]: print("  ",r)
# algemene steekproef
Pall=[q for q in primes(200000) if q>10000]; ok=0; rat=[]
for _ in range(100):
    p=random.choice([3,5,7,11,13]); q=random.choice(Pall); n=p*q; root=math.isqrt(n)
    res=wortelc(n,30*root)
    if res: ok+=1; rat.append(res[0]/root)
rat.sort(); print(f"\nalgemeen (100 willekeurige, p≤13): gelukt {ok}/100; k/√n mediaan {rat[len(rat)//2]:.2f}, 90% {rat[int(.9*len(rat))]:.2f}, max {rat[-1]:.2f}")
