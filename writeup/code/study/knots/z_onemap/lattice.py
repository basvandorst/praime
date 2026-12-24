# Lattice column sums: cells x_i = x0 * 2^(i/6), i = 0..ncell-1 (primes p = 1 mod 4); k-bins on the same lattice (n = floor(6 log2(k/x0))).
# For every cell pair (i <= j) and k-bin n: unweighted sums of S_i S_j / sqrt(N_i N_j) and counts, with G random prime groups per cell so that
# a group bootstrap can be run afterwards (S_ig stored per (i, n, g, h) as cross products). Also the window-weighted (Phi_4(k/M)) sums for the map.
# Usage: lattice.py x0 ncell kmax M G out.npz
import sys, math, numpy as np; from sympy import primerange
x0 = float(sys.argv[1]); nc = int(sys.argv[2]); KMAX = int(float(sys.argv[3])); M = float(sys.argv[4]); G = int(sys.argv[5]); out = sys.argv[6]; NOU = len(sys.argv) > 7 and sys.argv[7] == 'noU'
rng = np.random.default_rng(12345)
edges = x0 * 2.0 ** (np.arange(nc + 1) / 6.0)
Q = np.array([p for p in primerange(int(edges[0]), int(edges[-1]) + 1) if p % 4 == 1 and edges[0] <= p < edges[-1]])
cell = np.digitize(Q, edges) - 1; grp = rng.integers(0, G, len(Q))
N = np.array([(cell == i).sum() for i in range(nc)]); Ng = np.array([[((cell == i) & (grp == g)).sum() for g in range(G)] for i in range(nc)])
print('x0=%g ncell=%d primes=%d per cell %s' % (x0, nc, len(Q), N.tolist()), flush=True)
def tab(p):
    t = -np.ones(int(p), dtype=np.int8); t[0] = 0; t[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1; return t
nmin = int(math.floor(6 * math.log2(1.0 / x0))); nmax = int(math.floor(6 * math.log2(KMAX / x0))); NB = nmax - nmin + 1
pairs = [(i, j) for i in range(nc) for j in range(i, nc)]; npair = len(pairs)
cross_u = np.zeros((npair, NB, G, G)); cross_w = np.zeros((npair, NB, G, G))   # sum_k S_ig S_jh  (unweighted / weighted by w)
Pu = np.zeros((nc, NB, G)); Pw = np.zeros((nc, NB, G))                          # sum_k P_ig(k) (primes of group coprime to k)
cnt = np.zeros(NB); wsum = np.zeros(NB)
SEG = 200_000
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; nk = len(k); w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
    nb = (np.floor(6 * np.log2(k / x0))).astype(int) - nmin
    S = np.zeros((nc, G, nk), dtype=np.int32); P = np.zeros((nc, G, nk), dtype=np.int32)
    for idx, p in enumerate(Q):
        v = tab(int(p))[k % p]; S[cell[idx], grp[idx]] += v; P[cell[idx], grp[idx]] += (v != 0)
    # accumulate per k-bin
    for n in np.unique(nb):
        m = nb == n; wm = w[m]; cnt[n] += m.sum(); wsum[n] += wm.sum()
        Sm = S[:, :, m].astype(float); Pm = P[:, :, m].astype(float)
        Pu[:, n, :] += Pm.sum(axis=2); Pw[:, n, :] += (Pm * wm).sum(axis=2)
        for pi, (i, j) in enumerate(pairs):
            cross_w[pi, n] += (Sm[i] * wm) @ Sm[j].T
            if not NOU: cross_u[pi, n] += Sm[i] @ Sm[j].T
    print('k to %d done' % hi, flush=True)
np.savez(out, x0=x0, nc=nc, KMAX=KMAX, M=M, G=G, edges=edges, Q=Q, cell=cell, grp=grp, N=N, Ng=Ng, nmin=nmin, nmax=nmax, pairs=np.array(pairs),
         cross_u=(np.zeros(1) if NOU else cross_u.astype(np.float32)), cross_w=cross_w.astype(np.float32), Pu=Pu.astype(np.float32), Pw=Pw.astype(np.float32), cnt=cnt, wsum=wsum)
print('saved', out)
