# zeros of L(s, chi_D) and L(s, chi_{-4D}) to height 15 for the subsample moduli, chunk i of n
import sys, numpy as np, time, cypari2
ci, cn, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
pari = cypari2.Pari(); pari.allocatemem(300_000_000)
m = np.load('subsample_m.npy')[ci::cn]
print('chunk %d/%d: %d moduli' % (ci, cn, len(m)), flush=True)
Z1 = []; Z2 = []; t0 = time.time()
for i, mm in enumerate(m):
    D = int(mm) if mm % 4 == 1 else -int(mm)
    Z1.append(np.array([float(x) for x in pari('lfunzeros(lfuncreate(%d), 15)' % D)]))
    Z2.append(np.array([float(x) for x in pari('lfunzeros(lfuncreate(%d), 15)' % (-4 * D))]))
    if i % 500 == 0: print('  %d / %d (%.0f s)' % (i, len(m), time.time() - t0), flush=True)
np.savez(out, m=m, Z1=np.array(Z1, dtype=object), Z2=np.array(Z2, dtype=object), T=15.0)
print('done %.0f s' % (time.time() - t0))
