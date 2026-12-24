# Per-modulus group sums for the square-shift decomposition.  usage: colsums.py x1 x2 rlo rhi stride out.npz b1,b2,...
# For odd squarefree k in [rlo, rhi] x_c (every stride-th), primes p = 1 mod 4 in [x1, x2) split into 32 groups (16 per class mod 8):
#   Sg = sum chi(p/k), Pg = #nonzero, and per b: C1g = #{core(|k - b p|) = 1}, T2g = sum_{core = 2} (2/p), N2g = #{core = 2}.
import numpy as np, sys, math
from sympy import primerange
x1, x2, rlo, rhi, stride = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
out = sys.argv[6]; bs = [int(b) for b in sys.argv[7].split(',')]
xc = math.sqrt(x1 * x2)
P = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(P)
rng = np.random.default_rng(11)
grp = np.zeros(N, int)
for cls, off in ((1, 0), (5, 16)):
    idx = np.nonzero(P % 8 == cls)[0]; g = np.arange(len(idx)) % 16; rng.shuffle(g); grp[idx] = off + g
W = np.zeros((32, N), np.float32); W[grp, np.arange(N)] = 1
two = np.where(P % 8 == 1, 1.0, -1.0).astype(np.float32)
klo, khi = int(rlo * xc), int(rhi * xc) + 1
K = np.arange(klo | 1, khi, 2, dtype=np.int64)
sq = np.ones(len(K), bool)
for q in primerange(2, int(math.sqrt(khi)) + 1):
    sq[(K % (q * q)) == 0] = False
K = K[sq][::stride]; nk = len(K)
nmax = int(max(abs(khi - b * x1) for b in bs) + max(abs(klo - b * x2) for b in bs)) + 10
nmax = max(nmax, int(max(abs(K.max() - b * P.min()) for b in bs)), int(max(abs(K.min() - b * P.max()) for b in bs))) + 10
core = np.arange(nmax + 1, dtype=np.int64)
for q in primerange(2, int(math.sqrt(nmax)) + 1):
    q2 = q * q; idx = np.arange(q2, nmax + 1, q2)
    while len(idx):
        core[idx] //= q2; idx = idx[core[idx] % q2 == 0]
core[0] = 0
print('N', N, 'nk', nk, 'nmax', nmax, flush=True)
Sg = np.zeros((32, nk), np.float32); Pg = np.zeros((32, nk), np.float32)
C1 = {b: np.zeros((32, nk), np.float32) for b in bs}; T2 = {b: np.zeros((32, nk), np.float32) for b in bs}; N2 = {b: np.zeros((32, nk), np.float32) for b in bs}
chk = {b: 0 for b in bs}
CH = 3000
CHI = np.zeros((N, nk), np.int8)
for i, p in enumerate(P):
    t = -np.ones(p, np.int8); t[0] = 0; a = np.arange(1, p, dtype=np.int64); t[(a * a) % p] = 1
    CHI[i] = t[K % p]
    if i % 1000 == 0: print('prime', i, flush=True)
for c0 in range(0, nk, CH):
    c1 = min(nk, c0 + CH); kk = K[c0:c1]
    chi = CHI[:, c0:c1]
    chf = chi.astype(np.float32)
    Sg[:, c0:c1] = W @ chf; Pg[:, c0:c1] = W @ np.abs(chf)
    for b in bs:
        n = np.abs(kk[None, :] - b * P[:, None]); cr = core[n]
        m1 = (cr == 1); m2 = (cr == 2)
        chk[b] += int((chi[m1] != 1).sum())        # sanity: core-1 shifts must give symbol +1
        chk[b] += int((chi[m2] != two[:, None].repeat(c1 - c0, 1)[m2]).sum())  # core-2: symbol (2/p)
        C1[b][:, c0:c1] = W @ m1.astype(np.float32); T2[b][:, c0:c1] = W @ (m2 * two[:, None]).astype(np.float32); N2[b][:, c0:c1] = W @ m2.astype(np.float32)
    del chf, n, cr, m1, m2
    if (c0 // CH) % 5 == 0: print('chunk', c0, flush=True)
print('sanity mismatches (should be 0):', chk, flush=True)
np.savez_compressed(out, K=K, xc=xc, N=N, Sg=Sg, Pg=Pg, bs=np.array(bs), **{f'C1_{b}': C1[b] for b in bs}, **{f'T2_{b}': T2[b] for b in bs}, **{f'N2_{b}': N2[b] for b in bs})
print('saved', out)
