import random, sys, time
from lib import *
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
ps = [int(q) for q in pari.primes([7, 10000])]
for n in (3, 4):
    for T in (('all', 'sq') if n == 3 else ('all',)):
        bad = 0; N = 200
        for _ in range(N):
            p = random.choice(ps[:60]) if random.random()<0.3 else random.choice(ps)
            gc = [random.randrange(p) for _ in range(n)]
            if random.random() < 0.1: gc[1] = (gc[0]*gc[0]*pow(3,-1,p)) % p if n==3 else gc[1]   # P = 0 cases for cubics
            a, b = count(gc, p, T), enum(gc, p, T)
            if a != b: bad += 1; print("FAIL", n, T, p, gc, a, b)
        print("n=%d T=%s windows=%d failures=%d"%(n, T, N, bad), flush=True)
print(NC)
