# Hoe hangt het aantal stappen van de wortel-c-botsing af van de grootte van de c-verzameling? Theorie: relaties per c ~ K^2/n (voor c QR mod p en q),
# nodig ~2-3 relaties voor dezelfde c -> K ~ sqrt(n * const / |C_eff|), totaal werk ~ K*|C|.
import math, random
random.seed(21)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
def wortelc(n,C,kmax):
    inv={c:pow(c%n,-1,n) for c in C if math.gcd(c,n)==1}
    A={}; rels={c:[] for c in inv}
    for k in range(1,kmax+1):
        r=k*k%n
        if r in A:
            m=A[r]
            for g in (math.gcd(k-m,n),math.gcd(k+m,n)):
                if 1<g<n: return k
        for c,ic in inv.items():
            t=r*ic%n
            if t in A:
                m=A[t]
                for (k2,m2) in rels[c]:
                    if 1<math.gcd(k*m2-k2*m,n)<n: return k
                rels[c].append((k,m))
        A.setdefault(r,k)
    return None
Pq=[q for q in primes(300000) if q>20000]
sets={'C={-1}':[-1],'C={-1,2,-2}':[-1,2,-2],'C=±{1..3}\\{1}':[-1,2,-2,3,-3],'C=±{1..7}':[c for c in range(-7,8) if c not in (0,1,4,-4)],
      'C=±{1..13}':[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9)],'C=±{1..30}':[c for c in range(-30,31) if c not in (0,1) and abs(c) not in (4,9,16,25)]}
tests=[(random.choice([3,5,7,11]),random.choice(Pq)) for _ in range(80)]
print("80 willekeurige semipriemen, p<=11, q in [2e4,3e5]; zoekgrens 60*sqrt(n)")
print(f"{'verzameling':>16} {'|C|':>4} {'gelukt':>7} {'k/√n med':>9} {'k/√n 90%':>9} {'werk=k·|C| /√n med':>20}")
for name,C in sets.items():
    rs=[];fails=0
    for p,q in tests:
        n=p*q; root=math.isqrt(n); k=wortelc(n,C,60*root)
        if k is None: fails+=1
        else: rs.append(k/root)
    rs.sort(); L=len(C)
    if rs: print(f"{name:>16} {L:>4} {80-fails:>4}/80 {rs[len(rs)//2]:>9.2f} {rs[int(.9*len(rs))]:>9.2f} {rs[len(rs)//2]*L:>20.1f}")
    else: print(f"{name:>16} {L:>4} {0:>4}/80")
