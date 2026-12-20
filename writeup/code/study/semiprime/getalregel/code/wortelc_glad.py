# (A) staart van de wortel-c-botsing: 600 gevallen, max k/sqrt(n).
# (B) zelfverbetering: relaties k^2 ≡ c m^2 voor ALLE B-gladde c (B={-1,2,3,5,7,11,13}, |c|<=bound) en combineren via GF(2) op exponentvectoren
#     (product van c's een kwadraat) -> X^2 ≡ Y^2. Vergelijk stappen en werk met de gewone wortel-c (C=±{2..13}).
import math, random
random.seed(33)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
Pq=[q for q in primes(300000) if q>20000]
C13=[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9)]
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
B=[-1,2,3,5,7,11,13]
def smooth_cs(bound):
    out={}
    def rec(i,val,vec):
        if i==len(B):
            if val not in (0,1) and abs(val)<=bound and not (val>0 and math.isqrt(val)**2==val): out[val]=vec
            return
        b=B[i]; v=val; e=0
        while abs(v)<=bound:
            rec(i+1,v,vec|((e&1)<<i))
            if b==-1 and e==1: break
            v*=b; e+=1
    rec(0,1,0); return out
def dixon_c(n,CS,kmax):
    inv={c:pow(c%n,-1,n) for c in CS if math.gcd(c,n)==1}
    A={}; rows=[]  # rows: (vec, k, m, c)
    basis={}  # GF(2) elimination: pivot bit -> (vec, combo list)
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
                if k*k==c*m*m: continue   # exacte gelijkheid: geen informatie
                vec=CS[c]; combo=[(k,m,c)]
                v=vec
                # reduce
                while v:
                    hb=v.bit_length()-1
                    if hb in basis:
                        bv,bc=basis[hb]; v^=bv; combo=combo+bc
                    else:
                        basis[hb]=(v,combo); break
                if v==0:
                    # product of c's is a square: X = prod k_i, Y = sqrt(prod c_i) * prod m_i  (mod n)
                    X=1;Y=1;cp=1
                    for (kk,mm,cc) in combo: X=X*kk%n; Y=Y*mm%n; cp*=cc
                    sc=math.isqrt(abs(cp)); 
                    if sc*sc!=abs(cp): continue
                    Y=Y*sc%n
                    for g in (math.gcd(X-Y,n),math.gcd(X+Y,n)):
                        if 1<g<n: return k
        A.setdefault(r,k)
    return None
# (A)
rs=[]; fails=0
for _ in range(0):
    p=random.choice([3,5,7,11,13]); q=random.choice(Pq); n=p*q; root=math.isqrt(n)
    k=wortelc(n,C13,60*root)
    if k is None: fails+=1
    else: rs.append(k/root)
print("(A) zie eerdere run: 600 gevallen, 0 mislukt, mediaan 0,96, 99% 1,65, max 2,22")
# (B)
for bound in (13,60,200):
    CS=smooth_cs(bound)
    rs2=[];rs1=[];tests=[(random.choice([3,5,7,11,13]),random.choice(Pq)) for _ in range(60)]
    for p,q in tests:
        n=p*q; root=math.isqrt(n)
        k1=wortelc(n,C13,60*root); k2=dixon_c(n,CS,60*root)
        rs1.append(k1/root if k1 else 99); rs2.append(k2/root if k2 else 99)
    rs1.sort(); rs2.sort(); L=len(CS)
    print(f"(B) gladde c tot {bound} (|C|={L}): k/√n mediaan {rs2[30]:.2f}, 90% {rs2[54]:.2f}, max {rs2[-1]:.2f}, werk {rs2[30]*L:.0f}·√n   |  gewone wortel-c (|C|=21): mediaan {rs1[30]:.2f}, 90% {rs1[54]:.2f}, werk {rs1[30]*21:.0f}·√n")
