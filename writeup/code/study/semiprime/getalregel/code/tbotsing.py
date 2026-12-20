# Nieuwe methode uit idee 17: t_k = r_k^2 + r_k (mod n) met r_k = k^2 mod n. Botsing t_k = t_j  <=>  n | (r_k - r_j)(r_k + r_j + 1).
# "Gemengd" (p | r_k - r_j, q | r_k + r_j + 1) => ggd(r_k - r_j, n) = p.  Eén hash-opzoeking per stap. Vergelijk met wortel-c (≈9 opzoekingen/stap).
import math, random, statistics
random.seed(2024)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
def tbotsing(n,kmax):
    seen={}; steps=0; nonfactor=0
    for k in range(1,kmax+1):
        r=k*k%n; t=(r*r+r)%n
        if t in seen:
            j,rj=seen[t]
            for g in (math.gcd(r-rj,n),math.gcd(r+rj+1,n)):
                if 1<g<n: return k,g,nonfactor
            nonfactor+=1
        else: seen[t]=(k,r)
    return None,None,nonfactor
def jacobi(a,n):
    a%=n; r=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5): r=-r
        a,n=n,a
        if a%4==3 and n%4==3: r=-r
        a%=n
    return r if n==1 else 0
def wortelc(n,kmax):
    C=[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9) and jacobi(c%n,n)==1]
    inv={c:pow(c%n,-1,n) for c in C}; A={}; rels={c:[] for c in inv}; ops=0
    for k in range(1,kmax+1):
        r=k*k%n; ops+=1
        if r in A:
            m=A[r]
            for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                if 1<g<n: return k,ops
        for c,ic in inv.items():
            t=r*ic%n; ops+=1
            if t in A:
                m=A[t]
                for (k2,m2) in rels[c]:
                    if 1<math.gcd(k*m2-k2*m,n)<n: return k,ops
                rels[c].append((k,m))
        A.setdefault(r,k)
    return None,ops
Pq=[q for q in primes(300000) if q>20000]; Pm=[q for q in primes(2000) if q>100]
for label,gen in (("p<=13, q in [2e4,3e5]",lambda:(random.choice([3,5,7,11,13]),random.choice(Pq))),("gebalanceerd p,q in [100,2000]",lambda:tuple(sorted(random.sample(Pm,2))))):
    kt=[];kw=[];wt=[];ww=[];fails=0;nf=[]
    for _ in range(200):
        p,q=gen(); n=p*q; root=math.isqrt(n)
        k,g,nonf=tbotsing(n,40*root)
        k2,ops=wortelc(n,40*root)
        if k is None: fails+=1
        else: kt.append(k/root); wt.append(k/root); nf.append(nonf)
        if k2: kw.append(k2/root); ww.append(ops/root)
    kt.sort(); kw.sort(); ww.sort()
    print(f"[{label}] t-botsing: mislukt {fails}/200; stappen/√n mediaan {kt[len(kt)//2]:.2f}, 90% {kt[int(.9*len(kt))]:.2f}, max {kt[-1]:.2f}; werk = stappen (1 opzoeking/stap); nutteloze t-botsingen vóór succes: gem {statistics.mean(nf):.1f}")
    print(f"[{label}] wortel-c : stappen/√n mediaan {kw[len(kw)//2]:.2f}, 90% {kw[int(.9*len(kw))]:.2f}; werk/√n mediaan {ww[len(ww)//2]:.1f}")
# ook: priemen — hoe lang tot de eerste t-botsing (allemaal nutteloos) en hoeveel nutteloze botsingen per sqrt(n) stappen? (classificatie-signaal)
pr=[q for q in primes(300000) if 100000<q]; rows=[]
for n in random.sample(pr,100):
    root=math.isqrt(n); k,g,nonf=tbotsing(n,3*root); rows.append(nonf)
print(f"priemen n~1e5..3e5: binnen 3√n stappen gemiddeld {statistics.mean(rows):.1f} nutteloze t-botsingen, nooit een factor (uiteraard)")
