# Zelfverbetering t-botsing: meerdere transformaties t_c = r^2 + c*r tegelijk (botsing <=> (r-r')(r+r'+c) ≡ 0). Stappen vs werk.
import math, random
random.seed(77)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
def tb(n,C,kmax):
    seen=[{} for _ in C]
    for k in range(1,kmax+1):
        r=k*k%n
        for idx,c in enumerate(C):
            t=(r*r+c*r)%n; S=seen[idx]
            if t in S:
                rj=S[t]
                for g in (math.gcd(r-rj,n),math.gcd(r+rj+c,n)):
                    if 1<g<n: return k
            else: S[t]=r
    return None
Pq=[q for q in primes(300000) if q>20000]; tests=[(random.choice([3,5,7,11,13]),random.choice(Pq)) for _ in range(200)]
print("200 semipriemen p<=13; t_c = r²+c·r voor c in C; werk = stappen·|C|")
for C in ([1],[1,2],[1,2,3],[1,2,3,4,5,6],[1,3,5,7,9,11,13,15]):
    ks=[];fails=0
    for p,q in tests:
        n=p*q; root=math.isqrt(n); k=tb(n,C,60*root)
        if k is None: fails+=1
        else: ks.append(k/root)
    ks.sort(); L=len(C)
    print(f"  C={str(C):>28}: stappen/√n mediaan {ks[len(ks)//2]:.2f}, 90% {ks[int(.9*len(ks))]:.2f}, max {ks[-1]:.2f}; werk/√n mediaan {ks[len(ks)//2]*L:.2f}; mislukt {fails}")
