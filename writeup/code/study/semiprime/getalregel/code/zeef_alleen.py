# Hoe vaak is "eerste zeef-overlever >= ceil(sqrt n)" (zonder kwadraattest) al precies f?  Als 'half-echte' formule.
import math, random
random.seed(7)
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
Pb=[x for x in primes(1000) if x>2]; sample=[]
while len(sample)<400:
    p,q=random.sample(Pb,2); p,q=min(p,q),max(p,q); sample.append((p*q,p,q))
def first_survivor(n,M,sq):
    nm=n%M; k=math.isqrt(n); k+=(k*k<n)
    while ((k*k-nm)%M) not in sq: k+=1
    return k
for M in [1,16,48,144,720,5040,55440,720720]:
    sq={(x*x)%M for x in range(M)}
    ok=sum(1 for n,p,q in semis if first_survivor(n,M,sq)==(p+q)//2)
    ok2=sum(1 for n,p,q in sample if first_survivor(n,M,sq)==(p+q)//2)
    print(f"M={M:>7}: eerste overlever = f bij {ok:>3}/{len(semis)} semipriemen <=3000 ({100*ok/len(semis):4.1f}%)  en {ok2:>3}/400 willekeurige met p,q<1000 ({ok2/4:4.1f}%)")
