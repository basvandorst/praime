# Sieve ladder of the column MEAN for the integer window: m_z = delta_z * E_k[S^(z)_k], delta_z = P/J_z. argv: x1 x2 tag
import numpy as np, sys, time
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, jacobi_col
from sympy import primerange
x1, x2, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
di = np.load(f"int_{tag}.npz"); ks = di["ks"]; K = len(ks)
P = sum(1 for p in primerange(x1, x2) if p % 4 == 1)
spf = spf_sieve(int(ks.max()) + 1)
js0 = np.arange(x1, x2, dtype=np.int64); js0 = js0[js0 % 4 == 1]
# subsample k (every 4th) for speed at deep levels
sel = np.arange(0, K, 4); kk = ks[sel]
out = []
for z in (7, 13, 29, 71, 199, 499, 1000):
    js = js0.copy()
    for q in primerange(3, z + 1): js = js[js % q != 0]
    J = len(js); t0 = time.time()
    S = np.array([jacobi_col(int(k), js, spf).astype(np.int64).sum() for k in kk])
    m = P / J * S.mean(); se = P / J * S.std() / np.sqrt(len(kk))
    out.append((z, J, m, se)); print(f"[{tag}] z={z:5d} J={J:6d} delta={P/J:.4f} E[S^(z)]={S.mean():8.2f} delta*E={m:7.2f} +- {se:.2f}  ({round(time.time()-t0)}s)", flush=True)
np.save(f"ladder_{tag}.npy", np.array(out))
