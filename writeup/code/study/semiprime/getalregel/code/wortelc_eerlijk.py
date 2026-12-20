# Is het succes van de wortel-c-botsing "echt" (roosterstructuur) of "geluk" (p deelt toevallig k1 en k2, zodat ggd(k1 m2 - k2 m1, n) >= p zonder informatie)?
import math, random
random.seed(44)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
Pq=[q for q in primes(300000) if q>20000]
C13=[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9)]
def wortelc(n,kmax,p):
    inv={c:pow(c%n,-1,n) for c in C13 if math.gcd(c,n)==1}
    A={}; rels={c:[] for c in inv}
    for k in range(1,kmax+1):
        r=k*k%n
        if r in A:
            m=A[r]
            for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                if 1<g<n: return k,'kwadraatbotsing',False
        for c,ic in inv.items():
            t=r*ic%n
            if t in A:
                m=A[t]
                for (k2,m2) in rels[c]:
                    if 1<math.gcd(k*m2-k2*m,n)<n:
                        luck = (k%p==0 and k2%p==0) or (m%p==0 and m2%p==0) or (k%p==0 and m%p==0) or (k2%p==0 and m2%p==0)
                        return k,f'c={c}',luck
                rels[c].append((k,m))
        A.setdefault(r,k)
    return None,None,None
cnt={'echt':0,'geluk':0,'kwadraat':0}; ks={'echt':[],'geluk':[]}
for _ in range(300):
    p=random.choice([3,5,7,11,13]); q=random.choice(Pq); n=p*q; root=math.isqrt(n)
    k,how,luck=wortelc(n,60*root,p)
    if how=='kwadraatbotsing': cnt['kwadraat']+=1
    elif luck: cnt['geluk']+=1; ks['geluk'].append(k/root)
    else: cnt['echt']+=1; ks['echt'].append(k/root)
for key in ks: ks[key].sort()
print("300 gevallen p<=13:",cnt)
for key in ('echt','geluk'):
    L=ks[key]
    if L: print(f"  {key}: k/√n mediaan {L[len(L)//2]:.2f}, max {L[-1]:.2f}")
