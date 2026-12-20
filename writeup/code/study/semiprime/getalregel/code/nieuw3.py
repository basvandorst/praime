# Eigen vondsten, ronde 3. Test op alle oneven semipriemen p<q <= 3000.
import math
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
semis.sort(); given=[15,21,39,55,57]; hold=[33,35,51,65,77,85,91,95,115,119]

# A: eerste herhaling in de rij 1², 2², 3², … mod n  -> f
def A(n):
    seen=set()
    for k in range(1,n):
        r=k*k%n
        if r in seen: return k
        seen.add(r)
# C: zuiver goniometrisch: f = ½ Σ_{k=2}^{n-1} Σ_{j=0}^{k-1} cos(2π j n / k)
def C(n):
    s=0.0
    for k in range(2,n):
        for j in range(k): s+=math.cos(2*math.pi*j*n/k)
    return round(s/2)
# G: kleinste grondtal b>=2 waarin 1/n een zuiver repeterende breuk met periode precies 2 is; g=ggd(b-1,n); f=(g+n/g)/2
def G(n):
    for b in range(2,n):
        if math.gcd(b,n)!=1: continue
        if b%n!=1 and (b*b)%n==1:
            g=math.gcd(b-1,n)
            if 1<g<n: return (g+n//g)//2
            return None
# A2: hetzelfde met k² + k (rechthoeksgetallen) i.p.v. kwadraten? (verkenning)
def A2(n):
    seen=set()
    for k in range(1,n):
        r=k*(k+1)%n
        if r in seen: return k
        seen.add(r)
# A3: eerste herhaling van k³ mod n (verkenning)
def A3(n):
    seen=set()
    for k in range(1,n):
        r=pow(k,3,n)
        if r in seen: return k
        seen.add(r)

tests=[('A  eerste herhaalde waarde in 1²,2²,3²,… mod n',A,3000),('C  ½ ΣΣ cos(2πjn/k), k=2..n-1, j=0..k-1',C,400),
       ('G  kleinste grondtal met periode-2 breuk 1/n → ggd(b−1,n)',G,3000),
       ('A2 verkenning: eerste herhaling k(k+1) mod n',A2,3000),('A3 verkenning: eerste herhaling k³ mod n',A3,3000)]
print(f"{len(semis)} oneven semipriemen p<q <= 3000\n")
for name,fn,lim in tests:
    ok=g=h=tot=0; fails=[]
    for n,p,q in semis:
        if n>lim: continue
        tot+=1; f=(p+q)//2; v=fn(n)
        if v==f: ok+=1; g+=n in given; h+=n in hold
        elif len(fails)<6: fails.append((n,p,q,f,v))
    print(f"{name:62s} gegeven {g}/5 hold-out {h}/10 alle {ok}/{tot} (n<={lim}) missers {fails}")
print("\nRij kwadraten mod n voor de 5 opgaven (tot de eerste herhaling):")
for n in given:
    seq=[];seen=set()
    for k in range(1,n):
        r=k*k%n; seq.append(r)
        if r in seen: break
        seen.add(r)
    print(n,seq,"-> f =",len(seq))
