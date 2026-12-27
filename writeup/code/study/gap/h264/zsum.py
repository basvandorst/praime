"""zsum.py tag nz_lo nz_hi  -- truncated explicit-formula features on the sampled primes.

F1 point form      Z_T(p) = -2 sum_{0<gamma<=T} cos(gamma ln p)
F2 window form     W_T(p,h) = -2 sum_{0<gamma<=T} [ sqrt(p+h) cos(gamma ln(p+h) - phi)
                                                   - sqrt(p) cos(gamma ln p - phi) ] / |rho|
                   rho = 1/2 + i gamma, phi = arg rho = atan(2 gamma), h = 28.
C2 fake zeros      the same sums over the Riemann-von Mangoldt mean positions (no zeta data).

Partial sums are accumulated over zero blocks, so one pass gives every T of the ladder.
nz_lo..nz_hi: the block of zero indices (1-based, inclusive) added by this run; the running
accumulator is kept in <tag>_acc.npz so the held-out top block can be added later.
"""
import sys, math, time, json
import numpy as np

TAG, NZ_LO, NZ_HI = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
H = 28.0
NW = 25000                      # points used for the window form
ZF = '/home/bas/praime/writeup/data/riemann/odlyzko_zeros1.txt'
LADDER = [20, 50, 100, 300, 1000, 3000, 10000, 33190, 50000, 74921]
BLK = 400
t0 = time.time()

g = np.loadtxt(ZF, comments='#')
d = np.load(TAG + '_prep.npz')
p = d['p'].astype(np.int64)
L = np.log(p.astype(float))
Lh = np.log((p + H).astype(float))
sq, sqh = np.sqrt(p.astype(float)), np.sqrt((p + H).astype(float))

def rvm_inverse(j):
    """gamma with N(gamma) = j, N(T) = (T/2pi)ln(T/2pi e) + 7/8: the mean zero positions."""
    lo = np.full(len(j), 7.0); hi = np.full(len(j), 1e7)
    for _ in range(80):
        m = (lo + hi) / 2
        n = m / (2 * np.pi) * np.log(m / (2 * np.pi * math.e)) + 7 / 8
        up = n < j
        lo = np.where(up, m, lo); hi = np.where(up, hi, m)
    return (lo + hi) / 2

gf = rvm_inverse(np.arange(1, len(g) + 1, dtype=float))

try:
    acc = dict(np.load(TAG + '_acc.npz'))
    done = int(acc['done'])
except FileNotFoundError:
    acc = dict(Z=np.zeros(len(p)), Zf=np.zeros(len(p)), W=np.zeros(NW), done=np.int64(0))
    done = 0
assert done == NZ_LO - 1, 'blocks must be added in order: done=%d, lo=%d' % (done, NZ_LO)

out = {}
if TAG + '_feat.npz':
    pass
feat = {}
try:
    feat = dict(np.load(TAG + '_feat.npz'))
except FileNotFoundError:
    pass

Z, Zf, Wv = acc['Z'].copy(), acc['Zf'].copy(), acc['W'].copy()
levels = [T for T in LADDER if NZ_LO <= int((g <= T).sum()) <= NZ_HI or
          (int((g <= T).sum()) >= NZ_LO and int((g <= T).sum()) <= NZ_HI)]
cuts = sorted(set(int((g <= T).sum()) for T in LADDER if NZ_LO - 1 < int((g <= T).sum()) <= NZ_HI))
print('zero block %d..%d, cuts at %s' % (NZ_LO, NZ_HI, cuts), flush=True)

i = NZ_LO - 1
for c in cuts:
    while i < c:
        j = min(i + BLK, c)
        gb = g[i:j]
        Z -= 2 * np.cos(np.outer(L, gb)).sum(1)
        gfb = gf[i:j]
        Zf -= 2 * np.cos(np.outer(L, gfb)).sum(1)
        mod = 1.0 / np.sqrt(0.25 + gb ** 2)
        phi = np.arctan(2 * gb)
        Wv -= 2 * ((np.cos(np.outer(Lh[:NW], gb) - phi) * (sqh[:NW, None])
                    - np.cos(np.outer(L[:NW], gb) - phi) * (sq[:NW, None])) * mod).sum(1)
        i = j
    T = [t for t in LADDER if int((g <= t).sum()) == c][0]
    feat['Z_T%d' % T] = Z.copy()
    feat['Zf_T%d' % T] = Zf.copy()
    feat['W_T%d' % T] = Wv.copy()
    print('  T=%-7d n=%-7d Z rms %.3f  Zfake rms %.3f  W rms %.3e  (%.1fs)'
          % (T, c, Z.std(), Zf.std(), Wv.std(), time.time() - t0), flush=True)

np.savez_compressed(TAG + '_acc.npz', Z=Z, Zf=Zf, W=Wv, done=np.int64(NZ_HI))
np.savez_compressed(TAG + '_feat.npz', **feat)
print('saved %d features, %.1fs' % (len(feat), time.time() - t0))
