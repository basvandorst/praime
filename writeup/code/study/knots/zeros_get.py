# Zeros of L(s, chi_{d1}) and L(s, chi_{-4 d1}) for all odd squarefree k <= 7.5 M (d1 = k or -k, = 1 mod 4), up to height T, with pari. Saved to npz.
import sys, math, numpy as np, time, cypari2; from sympy import factorint
M = float(sys.argv[1]); T = float(sys.argv[2]); out = sys.argv[3]
pari = cypari2.Pari(); pari.allocatemem(600_000_000)
KMAX = int(7.5 * M) + 1; k = np.arange(3, KMAX, 2); sf = np.ones(len(k), dtype=bool)
for d in range(3, int(math.isqrt(KMAX)) + 1, 2): sf[(d * d - 3) // 2::d * d] = False
k = k[sf]; print('M = %.0f: %d odd squarefree k in [3, %d], zeros to height %.1f' % (M, len(k), KMAX, T), flush=True)
Z1 = []; Z2 = []; t0 = time.time()
for i, kk in enumerate(k):
    d1 = int(kk) if kk % 4 == 1 else -int(kk)
    z1 = [float(x) for x in pari('lfunzeros(lfuncreate(%d), %f)' % (d1, T))]
    z2 = [float(x) for x in pari('lfunzeros(lfuncreate(%d), %f)' % (-4 * d1, T))]
    Z1.append(np.array(z1)); Z2.append(np.array(z2))
    if i % 500 == 0: print('  %d / %d  (%.0f s)' % (i, len(k), time.time() - t0), flush=True)
np.savez(out, k=k, Z1=np.array(Z1, dtype=object), Z2=np.array(Z2, dtype=object), T=T, M=M)
print('done in %.0f s' % (time.time() - t0))
