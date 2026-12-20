# Breekt een gestructureerde iteratie de sqrt(p)-grens? Vergelijk x^2+1, x^2+x (t-kaart), x^2 (zuiver kwadrateren), x^3+1, x^2-2 (Lucas-achtig) als rho-kaart.
import math, random, time, statistics
random.seed(11)
exec(open('code/idee20_rho.py').read().split("def rho(")[0])   # isprime, randprime
def rho_map(n,fmap,x0=2,maxsteps=10**8):
    y=x0; r=1; steps=0
    while steps<maxsteps:
        x=y
        for _ in range(r): y=fmap(y,n)
        k=0; g=1
        while k<r:
            ys=y; q=1; m=min(128,r-k)
            for _ in range(m):
                y=fmap(y,n); q=q*abs(x-y)%n
            steps+=m; k+=m; g=math.gcd(q,n)
            if g!=1: break
        if g!=1:
            if g==n:
                while True:
                    ys=fmap(ys,n); g=math.gcd(abs(x-ys),n)
                    if g!=1: break
            return g,steps
        r*=2
    return None,steps
maps={'x²+1':lambda x,n:(x*x+1)%n,'x²+x (t-kaart)':lambda x,n:(x*x+x)%n,'x² (zuiver)':lambda x,n:(x*x)%n,'x³+1':lambda x,n:(x*x*x+1)%n,'x²−2':lambda x,n:(x*x-2)%n}
tests=[]
for _ in range(12):
    p=randprime(11); q=randprime(12); tests.append((p*q,p,q))
print("12 semipriemen van 22–23 cijfers (p ~ 1e10..1e11): stappen / sqrt(kleinste p)  (mediaan, 90%, max); None = geen factor binnen 1e7 stappen")
for name,fm in maps.items():
    ratios=[]; fails=0; t0=time.time()
    for n,p,q in tests:
        g,steps=rho_map(n,fm,maxsteps=10**7)
        if g in (p,q): ratios.append(steps/math.sqrt(min(p,q)))
        else: fails+=1
    ratios.sort()
    print(f"  {name:>16}: {('mediaan %.2f, 90%% %.2f, max %.2f'%(ratios[len(ratios)//2],ratios[int(.9*len(ratios))],ratios[-1])) if ratios else '—'}; mislukt/triviaal {fails}/12; {time.time()-t0:.0f}s")
