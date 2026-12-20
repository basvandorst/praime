# Voorspellend model voor de wortel-c-botsing.
# Per bruikbare c (kwadraat mod p én q; de helft van de Jacobi-+1 c's): 4 roosters van det n, punten in de driehoek 0<m<k<=K: ~K^2/(2n) elk,
# dus R_c ~ Poisson(λ), λ = 2K^2/n. Succes voor c zodra twee relaties in verschillende tekenklassen: P(fail_c) = 2e^{-λ/2} - e^{-λ}.
# P(geen succes bij K) = (2e^{-λ/2} - e^{-λ})^U met U = aantal bruikbare c's. Mediaan: los op = 1/2.
import math, random
random.seed(123)
exec(open('code/constante.py').read().split("Pq=[q for q")[0])
def K_model(U):
    x=1-math.sqrt(1-0.5**(1/U)); lam=-2*math.log(x); return math.sqrt(lam/2)
Pq=[q for q in primes(300000) if q>20000]
tests=[(random.choice([3,5,7,11,13]),random.choice(Pq)) for _ in range(200)]
print("U = bruikbare c's (geschat als helft van Jacobi-+1), model K/√n = sqrt(λ/2) met (2e^{-λ/2}-e^{-λ})^U = 1/2; gemeten mediaan; verhouding")
for Bc in (2,3,5,7,10,13,20,30):
    C=[c for c in range(-Bc,Bc+1) if c not in (0,1) and (abs(c)<2 or math.isqrt(abs(c))**2!=abs(c))]
    ks=[];Us=[]
    for p,q in tests:
        n=p*q; root=math.isqrt(n); Cn=[c for c in C if jacobi(c%n,n)==1]
        U=sum(1 for c in Cn if pow(c%p,(p-1)//2,p)==1 and pow(c%q,(q-1)//2,q)==1)   # echte U (alleen voor de controle, p,q bekend)
        Us.append(U); k,ops=run(n,Cn,80*root,False,False); ks.append(k/root if k else 80)
    ks.sort(); Ubar=sum(Us)/len(Us); km=K_model(max(Ubar,0.3))
    print(f"  C=±{{2..{Bc:>2}}}: |C|={len(C):>2}, gem. U={Ubar:4.1f} | model {km:5.2f} | gemeten {ks[100]:5.2f} (90%: {ks[180]:5.2f}) | gemeten/model {ks[100]/km:4.2f}")
