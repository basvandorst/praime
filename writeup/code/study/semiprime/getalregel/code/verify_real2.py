from math import isqrt, gcd
from fractions import Fraction as Fr
P=[(15,4),(21,5),(39,8),(55,8),(57,11),(33,7),(35,6),(51,10),(65,9),(77,9),(85,11),(91,10),(95,12),(115,14),(119,12)]
def csq(n): r=isqrt(n); return r+(r*r<n)
def issq(m): return m>=0 and isqrt(m)**2==m
F={}
# G1: floor-only divisor sum: sigma(n) = sum_k k*(floor(n/k)-floor((n-1)/k))
F['G1 floor-som sigma: (Σ k(⌊n/k⌋−⌊(n−1)/k⌋) − n − 1)/2']=lambda n:(sum(k*(n//k-(n-1)//k) for k in range(1,n+1))-n-1)//2
# G2: gcd-sum: f = (4n+1-Σ gcd(k,n))/4
F['G2 ggd-som: (4n + 1 − Σ_{k≤n} ggd(k,n)) / 4']=lambda n:Fr(4*n+1-sum(gcd(k,n) for k in range(1,n+1)),4)
# G3: count distinct squares mod n: f = (4R - n - 1)/2
F['G3 kwadraatresten: (4·#{x² mod n} − n − 1)/2']=lambda n:Fr(4*len({x*x%n for x in range(n)})-n-1,2)
# G4: number of x in [0,n) with x^2 ≡ x (idempotents) is 4 - constant, skip. Instead: sum over x of [x^2 ≡ 1 mod n] * x ... skip
# G5: count of k in [1,n] with k^2 ≡ 0 mod gcd? skip.  Use: number of pairs (x,y) in [0,n)^2 with xy ≡ 0 mod n = Σ_d|n d*phi(n/d)... = gcd-sum G -> same as G2; implement directly
F['G5 nulparen: (4n + 1 − #{(x,y): xy ≡ 0 mod n}) / 4']=lambda n:Fr(4*n+1-sum(1 for x in range(n) for y in range(n) if (x*y)%n==0),4)
# G6: Vieta: f = half the linear coefficient of monic quadratic with the two nontrivial divisors as roots  (needs divisors) -> same as F2; skip numeric.
# G7: number of solutions of x^2 ≡ y^2 (mod n) in [0,n)^2 is n * #(sqrt of 1) ... = 4n for odd semiprime? no: Σ_x #{y: y²≡x²} = n·4 if gcd(x,n)=1 else fewer. compute and see relation
F['G7 kwadraatcollisies: (#{(x,y): x² ≡ y² mod n} − 2n − 1) / 2  [experimenteel]']=lambda n:Fr(sum(1 for x in range(n) for y in range(n) if (x*x-y*y)%n==0)-2*n-1,2)
# G8: sum of n mod k over k: Σ_{k=1}^{n} (n mod k) - Σ_{k=1}^{n-1} ((n-1) mod k) = n-1 - (sigma(n)-n)   -> f = ((n-1) - Δ - 1)/2
F['G8 restsommen: ((n−1) − [S(n) − S(n−1)] − 1)/2 met S(m)=Σ_{k≤m} (m mod k)']=lambda n:Fr((n-1)-(sum(n%k for k in range(1,n+1))-sum((n-1)%k for k in range(1,n)))-1,2)
# G9: lattice points on hyperbola xy=n: f = (Σ x-coords − n − 1)/2
F['G9 roosterpunten xy=n: (Σ x − n − 1)/2']=lambda n:Fr(sum(x for x in range(1,n+1) for y in range(1,n+1) if x*y==n)-n-1,2)
# G10: smallest f with 4n + (2b)^2 = (2f)^2, i.e. hyperbola f^2 - b^2 = n, smaller f with b>=0
F['G10 hyperbool f²−b²=n: kleinste f>0 met b≥0 geheel']=lambda n:min(f for f in range(1,n+1) if issq(f*f-n))
# G11: number of k in [1,n] with gcd(k,n)=1 is phi; also count of k with k^2 ≡ 1 mod n times ... skip. Alternative: count x with x^2 ≡ 0 or x(x-1)≡0 ... skip
# G12: Σ_{k=1}^{n} ⌊n/k⌋ - Σ_{k=1}^{n} ⌊(n-1)/k⌋ = d(n)=4 constant; but Σ_k ⌊n/k⌋² - ⌊(n-1)/k⌋² = Σ_{d|n} (2n/d -1) = 2σ(n) - d(n)
F['G12 floor-kwadraten: (Σ_k (⌊n/k⌋² − ⌊(n−1)/k⌋²) + 4)/4 − (n+1)/2']=lambda n:Fr(sum((n//k)**2-((n-1)//k)**2 for k in range(1,n+1))+4,4)-Fr(n+1,2)
for name,f in F.items():
    r=[f(n) for n,_ in P]; ok5=all(f(n)==y for n,y in P[:5]); hold=sum(f(n)==y for n,y in P[5:])
    print(f"{'OK ' if ok5 else 'FAIL'} hold {hold:2d}/10  {name}   {[str(v) for v in r[:7]]}")
