"""Idee 9: a = f^2 + b^2 = (p^2+q^2)/2: alle priemfactoren ≡ 1 mod 4; census a priem."""
import math, sys, time, bisect, random
sys.path.insert(0, '.')
from r14_common import rijen_pqfb, zeef, miller_rabin
t0 = time.time()
def factor(a):
    out = []; d = 2
    while d*d <= a:
        while a % d == 0: out.append(d); a //= d
        d += 1
    if a > 1: out.append(a)
    return out
print("rij: a = f²+b² = (p²+q²)/2, ontbinding, alle factoren ≡ 1 mod 4?")
for n, p, q, f, b in rijen_pqfb():
    a = f*f + b*b; fa = factor(a)
    print(f"  n={n:6d}: a={a:4d} = {'·'.join(map(str, fa))}  {'priem' if len(fa)==1 else ''}  ggd(f,b)={math.gcd(f,b)}  alle ≡1 mod 4: {all(x % 4 == 1 for x in fa)}")
X = 10**6; s = zeef(X); P = [i for i in range(3, X+1) if s[i]]
cnt = tot = 0; base = 0.0; allmod = True; sample = []
for i, p in enumerate(P):
    if p*p > X: break
    j = bisect.bisect_right(P, X//p)
    for q in P[i+1:j]:
        a = (p*p+q*q)//2; tot += 1
        if miller_rabin(a, 8): cnt += 1
        base += 2/math.log(a)
        if tot % 997 == 0: allmod = allmod and all(x % 4 == 1 for x in factor(a))
print(f"census rijen pq ≤ {X}: a priem in {cnt}/{tot} = {cnt/tot:.4f}; basislijn 2/ln a = {base/tot:.4f}; verhoging ×{cnt/tot/(base/tot):.2f}; steekproef 'alle factoren ≡ 1 mod 4': {allmod}")
# verhoogde basislijn: willekeurige coprieme (x,y) met x²+y² ~ a-grootte
random.seed(9); hit = n2 = 0
for _ in range(20000):
    x = random.randrange(10**4, 10**5); y = random.randrange(1, x)
    if math.gcd(x, y) != 1 or (x+y) % 2 == 0: continue
    n2 += 1; hit += miller_rabin(x*x+y*y, 8)
print(f"  basislijn voor x²+y² met ggd(x,y)=1, x+y oneven, grootte ~10^9–10^10: {hit/n2:.4f} (2/ln ≈ {2/math.log(5e9):.4f}): dezelfde verhoging, dus geen extra puzzelstructuur")
# kans 7/7 bij de kleine set
small = [(p, q) for i, p in enumerate(P[:60]) for q in P[i+1:60] if p*q <= 230]
frac = sum(1 for p, q in small if miller_rabin((p*p+q*q)//2, 8))/len(small)
print(f"  onder de {len(small)} rijen met pq ≤ 230 heeft {frac:.3f} een priem a; kans op 7/7 bij toeval ≈ {frac**7:.3f}")
print("  stelling: ggd(f,b) deelt p en q, dus 1; a = f²+b² is oneven en een som van twee coprieme kwadraten, dus elke priemfactor is ≡ 1 mod 4 (−1 is kwadraatrest).")
print(f"tijd {time.time()-t0:.1f}s")
