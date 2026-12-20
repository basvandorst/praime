# Statistiek van de machtsbotsing: hoe vaak lukt het binnen 20*sqrt(n), en hoe groot is k/sqrt(n)? 300 willekeurige semipriemen, p<=13, q in [1e4,2e5].
import math, random
random.seed(11)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
Pq=[x for x in primes(200000) if x>10000]
def power_collision(n,e,kmax):
    seen={}
    for k in range(1,kmax+1):
        r=pow(k,e,n)
        for rr in (r,(n-r)%n):
            if rr in seen:
                m=seen[rr]
                for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                    if 1<g<n: return k
        seen.setdefault(r,k)
    return None
E=(2,3,5,7,11,13); ratios=[]; fails=0; per_e={e:0 for e in E}; theory_fail=0
N=300
for _ in range(N):
    p=random.choice([3,5,7,11,13]); q=random.choice(Pq); n=p*q; root=math.isqrt(n)
    best=None
    for e in E:
        k=power_collision(n,e,20*root)
        if k is not None and (best is None or k<best[0]): best=(k,e)
    # theorie: lukt als q ≡ 1 mod 4 of een oneven e<=13 deelt q-1 (of p-1 met e | p-1 en ... ) -- hier alleen q-1 en q mod 4
    th = (q%4==1) or any((q-1)%e==0 for e in (3,5,7,11,13))
    if not th: theory_fail+=1
    if best is None: fails+=1
    else: ratios.append(best[0]/root); per_e[best[1]]+=1
ratios.sort()
print(f"{N} semipriemen (p<=13, q in [1e4,2e5]); zoekgrens 20*sqrt(n) per macht")
print(f"  botsing gevonden: {N-fails}/{N} ({100*(N-fails)/N:.1f}%); theoretisch geen kleine structuur in q-1 (q≡3 mod 4 en geen e<=13 | q-1): {theory_fail} ({100*theory_fail/N:.1f}%)")
print(f"  k/sqrt(n): mediaan {ratios[len(ratios)//2]:.2f}, 90%-kwantiel {ratios[int(.9*len(ratios))]:.2f}, max {ratios[-1]:.2f}, min {ratios[0]:.2f}")
print(f"  winnende macht e: {per_e}")
