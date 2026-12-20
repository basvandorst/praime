# Laatste afweging: V4 (Jacobi ±{2..13} + kubus) vs V7 (Jacobi ±{2..7} + kubus) op 300 gevallen; mislukkingen binnen 30√n tellen als fallback-kosten.
import math, random, sys
sys.path.insert(0,'code')
random.seed(99)
exec(open('code/constante.py').read().split("Pq=[q for q")[0])   # hergebruik run(), jacobi(), primes()
Pq=[q for q in primes(300000) if q>20000]
tests=[(random.choice([3,5,7,11,13]),random.choice(Pq)) for _ in range(300)]
C13=[c for c in range(-13,14) if c not in (0,1) and abs(c) not in (4,9)]
C7=[c for c in range(-7,8) if c not in (0,1,4,-4)]
for name,C in (('V4 Jacobi ±{2..13}+kubus',C13),('V7 Jacobi ±{2..7}+kubus',C7)):
    ks=[];ws=[];fails=0
    for p,q in tests:
        n=p*q; root=math.isqrt(n); Cn=[c for c in C if jacobi(c%n,n)==1]
        k,ops=run(n,Cn,30*root,False,True)
        if k is None: fails+=1; ws.append(ops/root)
        else: ks.append(k/root); ws.append(ops/root)
    ks.sort(); ws.sort()
    print(f"{name}: k/√n med {ks[len(ks)//2]:.2f} 90% {ks[int(.9*len(ks))]:.2f} max {ks[-1]:.2f} | werk/√n med {ws[len(ws)//2]:.1f} 90% {ws[int(.9*len(ws))]:.1f} max {ws[-1]:.1f} | mislukt binnen 30√n: {fails}/300")
