import numpy as np, sys
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, odd_squarefree
from sympy import primerange
XC = 350000; top = int(1.3 * XC)
isp = np.zeros(top + 1, dtype=bool); isp[list(primerange(2, top + 1))] = True
spf = spf_sieve(int(1.06 * XC) + 2)
ks_sf = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)
ks_all = np.arange(int(0.95 * XC) | 1, int(1.05 * XC), 2)
def count(ks, A, Mmax, step=1):
    ms = np.arange(1, Mmax + 1)
    v = ks[:, None] + A * ms[None, :] ** 2
    return isp[v].sum(1)
for lab, ks in (("squarefree k", ks_sf), ("all odd k", ks_all)):
    for A, Mmax, nm in ((8, 47, "k+8m^2 (even core 2, s=+)"), (8, 10, "k+8m^2, m<=10"), (16, 33, "k+16m^2 (odd core 1, m even: 4(2m')^2)"), (4, 66, "k+4m^2 (odd core 1, all m)"), (24, 27, "k+24m^2 (core 6)")):
        n = count(ks, A, Mmax)
        s = f"{lab:13s} {nm:40s}: "
        for r in (1, 5, 3, 7):
            m = ks % 8 == r
            s += f" k={r}(8): {n[m].mean():.3f} (n={m.sum()})"
        print(s)
    # negative side: k - 8 m^2
    ms = np.arange(1, 48); v = ks[:, None] - 8 * ms[None, :] ** 2; n = isp[np.maximum(v, 0)].sum(1)
    print(f"{lab:13s} k-8m^2 (m<=47): " + " ".join(f"k={r}(8): {n[ks%8==r].mean():.3f}" for r in (1, 5, 3, 7)))
