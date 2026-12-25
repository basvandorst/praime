import random, time
from lib import *
random.seed(5)
for e in (20, 60, 200):
    p = int(pari.nextprime(10**e)); gc = [random.randrange(p) for _ in range(3)]
    t = time.time(); c = count(gc, p); print("n=3 p~1e%d: 3*count - p = %d  time=%.4fs"%(e, 3*c - p, time.time()-t))
ps = [int(q) for q in pari.primes([7, 3000])]; bad = 0
for _ in range(300):
    p = random.choice(ps); n = random.choice((3, 3, 4)) if p < 400 else 3; T = random.choice(('all', 'sq')) if n == 3 else 'all'
    gc = [random.randrange(p) for _ in range(n)]; bad += count(gc, p, T) != enum(gc, p, T)
print("exact-arithmetic version re-verified: 300 windows, failures", bad)
