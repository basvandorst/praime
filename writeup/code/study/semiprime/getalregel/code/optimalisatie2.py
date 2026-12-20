# Ronde 3: (1) kwadraatrest-regel, (2) beste zeefmodulus, (3) automatische zoektocht naar congruentiestellingen f mod l uit n mod M
import math, random
random.seed(1)
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
def issq(x):
    if x<0: return False
    r=math.isqrt(x); return r*r==x
P=primes(3000); semis=[]
for i,p in enumerate(P):
    if p==2: continue
    for q in P[i+1:]:
        if p*q>3000: break
        semis.append((p*q,p,q))
semis.sort()

# (1) Kwadraatrest-regel: eerste k >= ceil(sqrt n), k < n/2, met (k^2 mod n) een kwadraat m^2; g = ggd(k-m, n)
def fermat_steps(n):
    k=math.isqrt(n); k+=(k*k<n); s=0
    while True:
        s+=1
        if issq(k*k-n): return k,s
        k+=1
def sqrest(n):
    k=math.isqrt(n); k+=(k*k<n); s=0
    while 2*k<n:
        s+=1; r=k*k%n
        if issq(r):
            m=math.isqrt(r); g=math.gcd(k-m,n)
            if 1<g<n: return (g+n//g)//2,s,k
            g=math.gcd(k+m,n)
            if 1<g<n: return (g+n//g)//2,s,k
        k+=1
    return None,s,None
ok=0; worse=0
for n,p,q in semis:
    f,s,k=sqrest(n); ok+= f==(p+q)//2
print(f"(1) kwadraatrest-regel exact op {ok}/{len(semis)} oneven semipriemen <= 3000")
print("    stappen Fermat (eerste herhaling) vs kwadraatrest, lastige gevallen p klein:")
big=primes(2_000_000)
cases=[(3,999983),(3,1999993),(5,399989),(7,285713),(11,181211),(13,153991),(3,333331),(101,9973),(1009,1013),(1009,1999993)]
print(f"    {'n':>12} {'p':>5} {'q':>8} {'f':>8} {'Fermat':>8} {'kw.rest':>8} {'sqrt(n)':>8}")
for p,q in cases:
    n=p*q; f1,s1=fermat_steps(n) if (p+q)//2-math.isqrt(n)<3_000_000 else (None,None)
    f2,s2,k=sqrest(n)
    print(f"    {n:>12} {p:>5} {q:>8} {(p+q)//2:>8} {str(s1):>8} {s2:>8} {math.isqrt(n):>8}  {'OK' if f2==(p+q)//2 else 'MIS'}")
# gemiddelde over willekeurige semipriemen ~1e9..1e10
tot=0;cnt=0;mx=0
Pbig=[x for x in big if x>1000]
for _ in range(40):
    p=random.choice(Pbig); q=random.choice(Pbig)
    if p==q: continue
    n=p*q; f2,s2,k=sqrest(n); cnt+=1; tot+=s2; mx=max(mx,s2)
    assert f2==(p+q)//2,(n,p,q,f2)
print(f"    40 willekeurige semipriemen (p,q in 1000..2e6): gem. stappen {tot/cnt:.0f}, max {mx}, sqrt(n) ~ {math.isqrt(10**6*10**6*4):.0f}-ish; alle juist")

# (2) zeefmodulus: dichtheid van toegestane k (k^2-n kwadraat mod M), gemiddeld over de 587 semipriemen
print("\n(2) zeefdichtheid per modulus M (gemiddeld over 587 semipriemen):")
for M in [16,32,64,128,256,512,3,9,27,5,25,7,11,13,48,96,192,144,240,480,720,1440,5040,55440,65536]:
    sq={(x*x)%M for x in range(M)}
    dens=0
    for n,p,q in semis:
        nm=n%M; dens+=sum(1 for k in range(M) if ((k*k-nm)%M) in sq)/M
    print(f"    M={M:>6}: dichtheid {dens/len(semis):.4f}  (tabel {M} entries)")

# (3) congruentiestellingen: bepaalt n mod M de rest f mod l? Over alle oneven semipriemen p<q met n<=300000 (compleet genoeg).
print("\n(3) automatisch zoeken naar stellingen 'n mod M => f mod l':")
P2=primes(300000//3+1); semis2=[]
for i,p in enumerate(P2):
    if p==2: continue
    for q in P2[i+1:]:
        if p*q>300000: break
        semis2.append((p*q,(p+q)//2))
for l,M in [(2,4),(2,8),(4,8),(4,16),(8,16),(8,32),(16,32),(16,64),(32,64),(3,3),(3,9),(9,9),(9,27),(5,5),(5,25),(7,7),(7,49),(6,48),(12,48),(24,48),(24,96),(24,144),(48,96)]:
    table={}
    for n,f in semis2: table.setdefault(n%M,set()).add(f%l)
    uniq=sum(1 for v in table.values() if len(v)==1)
    avg=sum(len(v) for v in table.values())/len(table)
    # gewogen: fractie van semipriemen waarvan f mod l vastligt
    frac=sum(1 for n,f in semis2 if len(table[n%M])==1)/len(semis2)
    print(f"    f mod {l:>2} uit n mod {M:>3}: {uniq:>3}/{len(table):>3} restklassen eenduidig, gem. {avg:.2f} mogelijkheden van {l}, vastgelegd voor {100*frac:.1f}% van de semipriemen")
