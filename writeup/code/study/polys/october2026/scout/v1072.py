from sympy import primerange, n_order
# survivors: config L needs 3^a-4,3^a-2,3^a+2 prime powers ; R needs 3^a-2,3^a+2,3^a+4
# a prime p kills term 3^a+c for residue a mod ord if 3^a+c == 0 mod p (ignoring 3^a+c being a power of p: handled separately)
import itertools
def cover(L, primes):
    aliveL=set(range(L)); aliveR=set(range(L))
    used=[]
    for p in primes:
        if p==3: continue
        e=n_order(3,p)
        if L%e: continue
        killL=set();killR=set()
        for a in range(L):
            v=pow(3,a,p)
            for c in (-4,-2,2):
                if (v+c)%p==0: killL.add(a)
            for c in (-2,2,4):
                if (v+c)%p==0: killR.add(a)
        if killL&aliveL or killR&aliveR: used.append(p)
        aliveL-=killL; aliveR-=killR
    return aliveL,aliveR,used
for L in (12,24,36,48,60,72,120,144,180,240,360,720):
    aL,aR,used=cover(L,list(primerange(2,20000)))
    print(L,'L survivors',sorted(aL)[:12],len(aL),'R survivors',sorted(aR)[:12],len(aR),'primes used',used[:15])
