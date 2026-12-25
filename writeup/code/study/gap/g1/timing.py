import random, time, sys
from lib import *
random.seed(7)
for n in (3, 4):
    for e in ((4, 6, 7, 8, 9) if n == 3 else (4, 6, 7)):
        p = int(pari.nextprime(10**e)); gc = [random.randrange(p) for _ in range(n)]
        NC.update(ell=0, hyp=0, maxgenus=0, naive_time=0)
        t = time.time(); c = count(gc, p); dt = time.time() - t
        line = "n=%d p=%d count=%d expected~p/n=%d time=%.3fs curves ell=%d hyp=%d naive-genus2 part=%.3fs"%(n, p, c, p//n, dt, NC['ell'], NC['hyp'], NC['naive_time'])
        if e <= 6:
            g = setup(gc, p)[0]
            t = time.time(); ce = int(pari(f"sum(s=0,{p}-1,polisirreducible(Mod(1,{p})*({g}+s)))")); de = time.time() - t
            line += "  enumeration=%d (%s) %.1fs"%(ce, "OK" if ce == c else "MISMATCH", de)
        print(line, flush=True)
# elliptic part alone at large p (SEA), n = 4: sum_s chi(D(s)), D cubic in s
for e in (9, 12, 18, 30):
    p = int(pari.nextprime(10**e)); gc = [random.randrange(p) for _ in range(4)]
    g, D, ga, E, gp = setup(gc, p); t = time.time(); v = charsum(D, p, 's'); print("elliptic part n=4 p~1e%d sum=%d time=%.3fs"%(e, v, time.time()-t), flush=True)
# n = 3 at cryptographic size
p = int(pari.nextprime(10**60)); gc = [random.randrange(p) for _ in range(3)]
t = time.time(); c = count(gc, p); print("n=3 p~1e60 count - (p-1)/3 = %s time=%.4fs"%(c - (p-1)//3, time.time()-t))
