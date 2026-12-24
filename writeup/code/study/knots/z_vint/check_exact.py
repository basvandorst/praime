# Per-k exactness of the Gauss-sum formula: S_e(k) = (2/sqrt k) sum_{m=1}^{(k-1)/2} chi_k(m) X_e(m) for e = 1, 3 (windows W, W/3)
# and S^(3) = S_1 - chi_k(3) S_3, against direct summation. argv: x1 x2 nk
import numpy as np, math, sys
from common import *
x1, x2, nk = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
xc, js = cell(x1, x2)
spf = spf_sieve(int(1.2 * xc) + 2)
def e(x): return np.exp(2j * np.pi * x)
def D(L1, N, t): return e(L1 * t) * (e(N * t) - 1) / (e(t) - 1)
def window_e(ee):
    e4 = ee % 4
    L1 = -((-(x1 - ee * e4)) // (4 * ee)); L2 = -((-(x2 - ee * e4)) // (4 * ee))
    return L1, L2 - L1
rng = np.random.default_rng(1)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf)
worst = 0.0
for cls in (1, 3):
    kk = rng.choice(ks[ks % 4 == cls], nk, replace=False)
    for k in kk:
        k = int(k); m = np.arange(1, (k - 1) // 2 + 1, dtype=np.int64)
        chi = jacobi_col(k, m, spf).astype(float)
        inv4 = pow(4, -1, k)
        S_formula = {}
        for ee in (1, 3):
            e4 = ee % 4; c = (e4 * inv4) % k; L1, N = window_e(ee)
            A = e(m * c / k) * D(L1, N, m / k); X = A.real if cls == 1 else A.imag
            S_formula[ee] = 2 / math.sqrt(k) * np.dot(chi, X)
        col = jacobi_col(k, js, spf).astype(np.int64)
        S1 = col.sum(); S3 = col[js % 3 == 0].sum() * jacobi_col(k, np.array([3]), spf)[0]   # chi(3) S_3 = sum over j = 3 j'
        S_sieve_direct = col[js % 3 != 0].sum()
        chi3 = float(jacobi_col(k, np.array([3]), spf)[0])
        S_sieve_formula = S_formula[1] - chi3 * S_formula[3]
        err = max(abs(S1 - S_formula[1]), abs(S3 - chi3 * S_formula[3]), abs(S_sieve_direct - S_sieve_formula))
        worst = max(worst, err)
        print(f"k={k} (cls {cls}): S_int direct {S1:+d} formula {S_formula[1]:+.6f} | chi(3)S_3 direct {S3:+d} formula {chi3*S_formula[3]:+.6f} | sieved direct {S_sieve_direct:+d} formula {S_sieve_formula:+.6f}")
print("worst absolute error", worst)
