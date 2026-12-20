"""Idee 5: kettingbreuk van sqrt(m), m = pq: eerste k met ggd(Q_k, m) > 1, periodelengte, vergeleken met hyperbool en proefdeling."""
import math, sys, time
sys.path.insert(0, '.')
from r14_common import rijen_pqfb, controle, miller_rabin
def cf_hit(m, maxk=2_000_000):
    """loopt één periode (of maxk stappen); geeft (k eerste treffer ggd(Q_k,m)>1, factor, periodelengte)."""
    a0 = math.isqrt(m); Pk, Qk = 0, 1; k = 0; hit = (None, None)
    while k < maxk:
        a = (a0 + Pk)//Qk
        Pk = a*Qk - Pk; Qk = (m - Pk*Pk)//Qk; k += 1
        g = math.gcd(Qk, m)
        if 1 < g < m and hit[0] is None: hit = (k, g)
        if Qk == 1: return hit[0], hit[1], k
    return hit[0], hit[1], None
t0 = time.time()
print("getal: kettingbreukstappen tot ggd(Q_k, m) > 1 | hyperboolstappen d+1 | proefdeling (oneven kandidaten (p−1)/2) | periode")
wins = 0; tot = 0; rows = rijen_pqfb() + controle(50)
for idx, (n, p, q, f, b) in enumerate(rows):
    m = p*q; k, g, per = cf_hit(m)
    hyp = f - math.isqrt(m); tot += 1
    if k is not None and k < hyp + 1: wins += 1
    if idx < 7:
        print(f"  m={m:4d} ({p}·{q}): kettingbreuk k={k} (Q_k deelt {g}), hyperbool {hyp+1}, proefdeling {(p-1)//2}, periode {per}")
print(f"  kettingbreuk sneller dan hyperbool in {wins}/{tot} gevallen; zonder treffer in de hele periode: {sum(1 for n,p,q,f,b in rows if cf_hit(p*q)[0] is None)} van 98 (bv. 65: periode 1)")
# regimes
import random
random.seed(11)
def nextprime(x):
    x |= 1
    while not miller_rabin(x): x += 2
    return x
regimes = {"A": (nextprime(int(10**7.5) - 10**5), nextprime(int(10**7.5) + 10**5)), "D": (nextprime(10**7), nextprime(10**8)),
           "B": (nextprime(10**6), nextprime(10**9)), "C": (nextprime(10**3), nextprime(10**12))}
for naam, (p, q) in regimes.items():
    m = p*q; t1 = time.time(); k, g, per = cf_hit(m, 1_500_000); f = (p+q)//2
    print(f"  regime {naam}: kettingbreuk {'k='+str(k)+' (factor '+str(g)+')' if k else 'geen treffer binnen 1,5·10⁶ stappen'} in {time.time()-t1:.2f}s; hyperbool zou {f-math.isqrt(m)} stappen kosten, proefdeling {(p-1)//2}")
print("  (het ggd(Q_k, m)-criterium is het SQUFOF-beginsel van Shanks; de vergelijking met de hyperbool per regime is van hier)")
print(f"tijd {time.time()-t0:.1f}s")
