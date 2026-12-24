# zeros of L(s, chi_D) and L(s, chi_{-4D}) to height T for odd squarefree m in [LO, HI), chunk i of n
import sys, math, numpy as np, time, cypari2
LO, HI, T, ci, cn, out = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
pari = cypari2.Pari(); pari.allocatemem(300_000_000)
m = np.arange(LO | 1, HI, 2); sf = np.ones(len(m), bool)
for d in range(3, math.isqrt(HI) + 1, 2):
    first = ((-(LO | 1)) % (d * d)); # index of first multiple of d^2 among odd numbers
    idx = np.nonzero(m % (d * d) == 0)[0]; sf[idx] = False
m = m[sf]; m = m[ci::cn]
print('chunk %d/%d: %d moduli' % (ci, cn, len(m)), flush=True)
Z1 = []; Z2 = []; t0 = time.time()
for i, mm in enumerate(m):
    D = int(mm) if mm % 4 == 1 else -int(mm)
    Z1.append(np.array([float(x) for x in pari('lfunzeros(lfuncreate(%d), %f)' % (D, T))]))
    Z2.append(np.array([float(x) for x in pari('lfunzeros(lfuncreate(%d), %f)' % (-4 * D, T))]))
    if i % 1000 == 0: print('  %d / %d (%.0f s)' % (i, len(m), time.time() - t0), flush=True)
np.savez(out, m=m, Z1=np.array(Z1, dtype=object), Z2=np.array(Z2, dtype=object), T=T)
print('done %.0f s' % (time.time() - t0))
