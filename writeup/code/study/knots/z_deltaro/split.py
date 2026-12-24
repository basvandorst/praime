# Smooth/rough (7-smooth core of |N - k|) split of the per-element column means; Delta_sm, Delta_ro at z = 7 (10f definition).
import numpy as np, sys, time
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, jacobi_col, odd_squarefree
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
d = np.load(f"permean_{tag}.npz"); js, isp, smallest, ks = d["js"], d["isp"], d["smallest"], d["ks"]
K = len(ks); J = len(js); P = int(isp.sum())
spf = spf_sieve(int(ks.max()) + 1)
nmax = int(max(x2, ks.max()) - min(x1, ks.min()) + 2)
# 7-smooth core <=> the 7-rough part of n is a perfect square
t = np.arange(nmax, dtype=np.int64)
for q in (2, 3, 5, 7):
    while True:
        z_ = (t % q == 0) & (t > 0)
        if not z_.any(): break
        t[z_] //= q
r = np.sqrt(t).round().astype(np.int64); sm7 = (r * r == t); sm7[0] = False
rs_sm = np.zeros(J, dtype=np.int64); rs_ro = np.zeros(J, dtype=np.int64); t0 = time.time()
for i, k in enumerate(ks):
    v = jacobi_col(int(k), js, spf).astype(np.int64); m = sm7[np.abs(js - int(k))]
    rs_sm += v * m; rs_ro += v * (~m)
    if i % 5000 == 0: print(i, round(time.time() - t0), flush=True)
csm, cro = rs_sm / K, rs_ro / K
m7 = smallest > 7; delta = P / m7.sum()
Dsm = csm[isp].sum() - delta * csm[m7].sum(); Dro = cro[isp].sum() - delta * cro[m7].sum()
print(f"[{tag}] z=7: Delta_sm = {Dsm:.2f}, Delta_ro = {Dro:.2f}, total {Dsm + Dro:.2f}")
s = np.sqrt(js).round().astype(np.int64); issq = (s * s == js) & m7
print(f"  squares' thinned parts: smooth {delta*csm[issq].sum():.2f} rough {delta*cro[issq].sum():.2f}; residual after removing squares: smooth {Dsm + delta*csm[issq].sum():.2f} rough {Dro + delta*cro[issq].sum():.2f}")
np.savez_compressed(f"split_{tag}.npz", csm=csm, cro=cro)
