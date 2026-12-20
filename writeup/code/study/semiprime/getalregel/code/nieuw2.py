# LET OP (review 6 dec): functie I(n) gebruikt round(3*s) over alle k<n; voor n > ~150000 kan uitdoving een verkeerd geheel getal geven. Sommeer k < n/2 en verdubbel (zie artefact-kaart eenheidswortels v9).
# Zelf bedachte wegen (niet uit een boek). Test op 5 paren, 10 hold-out en alle oneven semipriemen p<q <= 3000 (tenzij te duur).
import math
from fractions import Fraction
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
semis.sort()
given=[15,21,39,55,57]; hold=[33,35,51,65,77,85,91,95,115,119]

# K: cijfersommen in ALLE grondtallen. A(n)=sum_{b=2..n} s_b(n). D=A(n)-A(n-1). f=(n+1-D)/2
def s_b(n,b):
    s=0
    while n: s+=n%b; n//=b
    return s
def A(n): return sum(s_b(n,b) for b in range(2,n+1))
def K(n): return (n+1-(A(n)-A(n-1)))//2

# K2: alleen de laatste cijfers: sum_b (n mod b) - sum_b ((n-1) mod b)  (bekend als restsommen; ter vergelijking)
def K2(n):
    D=sum(n%b for b in range(2,n+1))-sum((n-1)%b for b in range(2,n))
    return (n+1-D)//2  # verwacht: zelfde D? (controle)

# S: regelmatige veelhoeken (>=3 hoekpunten) met hoekpunten op een regelmatige n-hoek. Aantal = 2f+1.
def S(n):
    seen=set()
    for s in range(1,n):
        for i in range(n):
            orb=frozenset((i+j*s)%n for j in range(n))
            if len(orb)>=3: seen.add(orb)
    return (len(seen)-1)//2

# X: bitrijtjes van lengte n die gelijk zijn aan een echte rotatie van zichzelf: aantal + 2 = 2^p + 2^q
def mobius(d):
    r=1; x=d; k=2
    while k*k<=x:
        if x%k==0:
            x//=k
            if x%k==0: return 0
            r=-r
        k+=1
    if x>1: r=-r
    return r
def periodic_count(n): return 2**n - sum(mobius(d)*2**(n//d) for d in range(1,n+1) if n%d==0)
def periodic_brute(n):
    c=0
    for s in range(2**n):
        w=format(s,f'0{n}b')
        if any(w[d:]+w[:d]==w for d in range(1,n)): c+=1
    return c
def X(n):
    r=periodic_count(n)+2; bits=[i for i in range(n+1) if r>>i&1]
    return (bits[0]+bits[1])//2 if len(bits)==2 else None

# I: goniometrie. J2(n) = 3 * sum_{ggd(k,n)=1} 1/sin^2(pi k/n);  f = sqrt((n+1)^2 - J2)/2
def I(n):
    s=sum(1/math.sin(math.pi*k/n)**2 for k in range(1,n) if math.gcd(k,n)==1)
    J2=round(3*s); v=(n+1)**2-J2
    r=math.isqrt(v) if v>=0 else -1
    return r//2 if r*r==v else None

# AC: rang over Q van de matrix (i*j mod n), i,j=1..n-1  (verkenning)
def rankQ(M):
    M=[[Fraction(x) for x in row] for row in M]; r=0; rows=len(M); cols=len(M[0])
    for c in range(cols):
        piv=next((i for i in range(r,rows) if M[i][c]!=0),None)
        if piv is None: continue
        M[r],M[piv]=M[piv],M[r]
        for i in range(rows):
            if i!=r and M[i][c]!=0:
                fac=M[i][c]/M[r][c]; M[i]=[a-fac*b for a,b in zip(M[i],M[r])]
        r+=1
    return r
def AC(n): return rankQ([[i*j%n for j in range(1,n)] for i in range(1,n)])
def AC2(n): return rankQ([[1 if i*j%n==0 else 0 for j in range(n)] for i in range(n)])
def AC3(n): return rankQ([[pow(i,j,n) for j in range(1,n)] for i in range(1,n)])  # i^j mod n

tests=[('K  cijfersommen alle grondtallen: f=(n+1-(A(n)-A(n-1)))/2',K,3000),
       ('K2 controle: restsommen (bekend)',K2,3000),
       ('S  regelmatige veelhoeken in n-hoek: f=(aantal-1)/2',S,400),
       ('X  rotatie-symmetrische bitrijtjes: aantal+2 = 2^p+2^q',X,3000),
       ('I  goniometrie: f=sqrt((n+1)^2-3*sum csc^2)/2',I,3000)]
print(f"{len(semis)} oneven semipriemen p<q <= 3000\n")
for name,fn,lim in tests:
    ok=g=h=tot=0; fails=[]
    for n,p,q in semis:
        if n>lim: continue
        tot+=1; f=(p+q)//2; v=fn(n)
        if v==f: ok+=1; g+=n in given; h+=n in hold
        elif len(fails)<5: fails.append((n,v))
    print(f"{name:62s} gegeven {g}/5 hold-out {h}/10 alle {ok}/{tot} (n<={lim}) missers {fails}")
print("\nX brute force vs Möbius: n=15:",periodic_brute(15),periodic_count(15),"= 2^3+2^5-2 =",2**3+2**5-2,
      "| n=21:",periodic_brute(21),periodic_count(21),"=",2**3+2**7-2)
print("K detail n=15: A(15)=",A(15),"A(14)=",A(14))
print("\nVerkenning rangen (n, p, q, f | rang(ij mod n), rang([ij=0]), rang(i^j mod n)):")
for n,p,q in semis:
    if n>130: break
    print(n,p,q,(p+q)//2,'|',AC(n),AC2(n),AC3(n))
