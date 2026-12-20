# Nieuwe invalshoeken (geen sigma/Fermat-verkleding). Test op de 5 paren, 10 hold-out en alle oneven semipriemen p<q <= 3000.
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
semis.sort()
given=[15,21,39,55,57]; hold=[33,35,51,65,77,85,91,95,115,119]

def fsplit(g,n):  # f uit een niet-triviale deler g
    if g is None or g<=1 or g>=n or n%g: return None
    return (g+n//g)//2

# N1 Kempner: kleinste k met n | k!
def kempner(n):
    k=1; r=1
    while True:
        k+=1; r=r*k%n
        if r==0: return k
def N1(n): S=kempner(n); return fsplit(S,n)

# N2 Pell: fundamentele oplossing x^2 - n y^2 = 1 via kettingbreuk; g = ggd(x-1, n)
def cf_sqrt(n):
    a0=math.isqrt(n); m,d,a=0,1,a0; seq=[a0]; Q=[1]
    while True:
        m=d*a-m; d=(n-m*m)//d; a=(a0+m)//d; seq.append(a); Q.append(d)
        if a==2*a0: return seq,Q
def pell(n):
    seq,_=cf_sqrt(n); per=len(seq)-1
    h0,h1=1,seq[0]; k0,k1=0,1
    for a in seq[1:]:
        if h1*h1-n*k1*k1==1: return h1,k1
        h0,h1=h1,a*h1+h0; k0,k1=k1,a*k1+k0
    # periode oneven: tweede doorloop
    for a in seq[1:]:
        if h1*h1-n*k1*k1==1: return h1,k1
        h0,h1=h1,a*h1+h0; k0,k1=k1,a*k1+k0
    return h1,k1
def N2(n):
    x,y=pell(n); g=math.gcd(x-1,n)
    if g in (1,n): g=math.gcd(x+1,n)
    return fsplit(g,n)

# N3 midden van de periode van de kettingbreuk van sqrt(n): noemer Q daar is p, 2p, q of 2q
def N3(n):
    seq,Q=cf_sqrt(n); per=len(seq)-1
    if per%2: return None
    g=Q[per//2]
    if g%2==0: g//=2
    return fsplit(g,n)

# N4 Pollard-rho met x -> x^2+1, start 2, Floyd
def N4(n):
    x=y=2
    for _ in range(100000):
        x=(x*x+1)%n; y=(y*y+1)%n; y=(y*y+1)%n
        g=math.gcd(abs(x-y),n)
        if g>1: return fsplit(g,n)
    return None

# N5 Lyndon-woorden / irreducibele binaire polynomen van graad n: L(n) = (1/n) sum mu(d) 2^(n/d)
# De REGEL: 2^n + 2 - n*L(n) = 2^p + 2^q  -> lees p,q af uit de bits. (L berekend via Möbius; voor n<=24 ook brute force gecontroleerd)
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
def lyndon(n): return sum(mobius(d)*2**(n//d) for d in range(1,n+1) if n%d==0)//n
def lyndon_brute(n):
    c=0
    for s in range(2**n):
        w=format(s,f'0{n}b'); 
        if all(w[d:]+w[:d]>w for d in range(1,n)): c+=1
    return c
def N5(n):
    r=2**n+2-n*lyndon(n); bits=[i for i in range(n+1) if r>>i&1]
    if len(bits)!=2 or (1<<bits[0])+(1<<bits[1])!=r: return None
    return (bits[0]+bits[1])//2

# N6 sterren: aantal regelmatige n-puntige sterveelhoeken = (phi(n)-2)/2 ; f = (n-1)/2 - sterren
def phi(n): return sum(1 for k in range(1,n+1) if math.gcd(k,n)==1)
def N6(n): return (n-1)//2 - (phi(n)-2)//2

# N8 projectieve lijn P^1(Z/nZ): psi(n) = #{(x,y): ggd(x,y,n)=1}/phi(n) ; f = (psi - n - 1)/2
def N8(n):
    cnt=sum(phi(math.gcd(x,n))*(n//math.gcd(x,n)) for x in range(n))
    psi=cnt//phi(n); return (psi-n-1)//2

# N9 trap: n als som van zo weinig mogelijk (>=3) opeenvolgende positieve gehele getallen; f=(aantal termen + middelste)/2
def N9(n):
    for m in range(3,n+1):
        # m termen beginnend bij a: m*a + m(m-1)/2 = n
        t=n-m*(m-1)//2
        if t<=0: return None
        if t%m==0:
            a=t//m
            if m%2==1: return (m + (a+m//2))//2
            return None  # even aantal termen: geen middelste; sla over
    return None

# N10 spectrum unitaire Cayley-graaf: eigenwaarden zijn Ramanujan-sommen c_n(k); de twee negatieve verschillende zijn -(p-1), -(q-1)
def N10(n):
    units=[j for j in range(1,n) if math.gcd(j,n)==1]
    vals=set()
    for k in range(1,n):
        c=sum(math.cos(2*math.pi*j*k/n) for j in units); vals.add(round(c))
    neg=sorted(v for v in vals if v<0)
    if len(neg)!=2: return None
    return (2-neg[0]-neg[1])//2

tests={'N1 Kempner S(n)=min k met n|k!':N1,'N2 Pell-vergelijking x²−ny²=1, ggd(x−1,n)':N2,
       'N3 midden periode kettingbreuk √n':N3,'N4 Pollard-rho x→x²+1':N4,
       'N5 Lyndon/irreducibele polynomen: bits van 2ⁿ+2−n·L(n)':N5,'N6 sterveelhoeken':N6,
       'N8 projectieve lijn P¹(Z/n)':N8,'N9 trap: minste (≥3) opeenvolgende getallen':N9,
       'N10 spectrum unitaire Cayley-graaf':N10}
print(f"{len(semis)} oneven semipriemen p<q <= 3000\n")
for name,fn in tests.items():
    ok=g=h=0; fails=[]
    for n,p,q in semis:
        f=(p+q)//2
        if name.startswith('N10') and n>600: continue
        v=fn(n)
        if v==f:
            ok+=1; g+=n in given; h+=n in hold
        elif len(fails)<6: fails.append((n,v))
    tot=len(semis) if not name.startswith('N10') else sum(1 for s in semis if s[0]<=600)
    print(f"{name:58s} gegeven {g}/5  hold-out {h}/10  alle {ok}/{tot}  eerste missers {fails}")
print("\nControle Lyndon brute force vs Möbius voor n=15,21:", [(n,lyndon(n),lyndon_brute(n)) for n in (15,21)])
print("Pell-fundamentaaloplossingen:", {n:pell(n) for n in given})
print("Kettingbreuk √n (periode) en Q:", {n:cf_sqrt(n) for n in given})
