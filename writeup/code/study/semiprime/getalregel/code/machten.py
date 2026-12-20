# Verder redeneren over "eerste herhaald kwadraat".
# (1) tweede herhaling = f + p  -> p = k2 - k1, q = 3 k1 - k2.
# (2) k^e mod n voor oneven e: botsing r_k = ±r_m geeft factor via ggd(k-m,n) of ggd(k+m,n); verwacht ~sqrt(n) stappen als e | q-1, e niet | p-1.
import math, random
random.seed(3)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
P=primes(3000); semis=[]
for i,p in enumerate(P):
    if p==2: continue
    for q in P[i+1:]:
        if p*q>3000: break
        semis.append((p*q,p,q))

def first_two_repeats(n):
    seen=set(); hits=[]
    for k in range(1,n):
        r=k*k%n
        if r in seen:
            hits.append(k)
            if len(hits)==2: return hits
        seen.add(r)
ok=0; bad=[]
for n,p,q in semis:
    k1,k2=first_two_repeats(n)
    if k2-k1==p and 3*k1-k2==q: ok+=1
    else: bad.append((n,p,q,k1,k2))
print(f"(1) tweede herhaling: p = k2-k1 en q = 3k1-k2 klopt voor {ok}/{len(semis)} semipriemen <= 3000; uitzonderingen: {bad[:8]}")

def power_collision(n,e,kmax=None):
    """scan k=1..: r=k^e mod n; botsing met r of n-r eerder gezien -> probeer ggd. return (stappen, factor) of (stappen,None)"""
    seen={}; kmax=kmax or n//2
    for k in range(1,kmax+1):
        r=pow(k,e,n)
        for rr,sign in ((r,1),((n-r)%n,-1)):
            if rr in seen:
                m=seen[rr]
                for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                    if 1<g<n: return k,g
        seen.setdefault(r,k)
    return kmax,None

print("\n(2) machten k^e mod n, stappen tot de eerste bruikbare botsing (None = geen gevonden binnen n/2):")
cases=[(3,999983),(3,1000003),(3,1999993),(5,399989),(5,400009),(7,285709),(11,181211),(13,153991),(3,333331),(101,9973),(1009,1013),(3,100003),(3,100019),(5,100003),(7,100003)]
print(f"   {'n':>10} {'p':>5} {'q':>8} {'q-1 mod 3,5,7':>14} {'sqrt n':>7} {'Fermat':>8} | " + " ".join(f"{'e='+str(e):>8}" for e in (2,3,5,7,11)))
for p,q in cases:
    n=p*q; f=(p+q)//2; root=math.isqrt(n); ferm=f-root
    row=[]
    for e in (2,3,5,7,11):
        k,g=power_collision(n,e,kmax=min(n//2, 60*root+50000))
        row.append(f"{str(k)+('✓' if g else '✗'):>8}")
    print(f"   {n:>10} {p:>5} {q:>8} {str(((q-1)%3,(q-1)%5,(q-1)%7)):>14} {root:>7} {ferm:>8} | "+" ".join(row))

# (3) gecombineerde strategie: e in {2,3,5,7,11,13} in lockstep; kosten = aantal e's * k
print("\n(3) gecombineerd (e = 2,3,5,7,11,13 tegelijk): k bij eerste bruikbare botsing, over 60 willekeurige semipriemen met p<=13, q in 1e4..2e5")
Pq=[x for x in primes(200000) if x>10000]; tot=0; worst=0; fe=0
rows=[]
for _ in range(60):
    p=random.choice([3,5,7,11,13]); q=random.choice(Pq); n=p*q; root=math.isqrt(n); f=(p+q)//2
    best=None
    for e in (2,3,5,7,11,13):
        k,g=power_collision(n,e,kmax=min(n//2,f))
        if g and (best is None or k<best[0]): best=(k,e,g)
    k,e,g=best
    rows.append((n,p,q,root,f-root,k,e))
    tot+=k; worst=max(worst,k); fe+=f-root
print(f"   gem. k = {tot/60:.0f}, slechtste k = {worst}; Fermat gem. = {fe/60:.0f}")
print("   voorbeelden (n,p,q,sqrt n, Fermat-stappen, k, e):")
for r in sorted(rows,key=lambda r:-r[5])[:6]: print("   ",r)
for r in sorted(rows,key=lambda r:r[5])[:4]: print("   ",r)
