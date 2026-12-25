# (a) BM closed form with L <= j <= n-L; (b) D_j(c) = q^k [1 + sum_{L=k+1}^{min(j,n-j)} q^{-L} F_L(c)],
#     F_L(c) = sum_{lambda in C_L} psi(-lambda.c - next(lambda)), C_L = padded sequences of complexity L;
# (c) |C_L| = (q-1) q^{2L-k-1} and Parseval: mean_c |F_L(c)|^2 = |C_L|  =>  Var_c D_j = h (1-1/q) depth.
import numpy as np, itertools, collections, json, sys
from core import *
from bm_form import bm_next

def run(q, n, m, j_list):
    k = n - m; w = np.exp(2j * np.pi / q)
    lams = list(itertools.product(range(q), repeat=m)); L_arr = np.array(lams)
    comp = []; nxt = []
    for lam in lams:
        lam_full = [0] * n
        for idx, i in enumerate(range(n - 1, n - m - 1, -1)): lam_full[i] = lam[idx]
        L, nx = bm_next(lam_full, q); comp.append(L); nxt.append(nx)
    comp = np.array(comp); nxt = np.array(nxt)
    sizes = collections.Counter(comp.tolist())
    size_ok = all(sizes.get(L, 0) == (q - 1) * q ** (2 * L - k - 1) for L in range(k + 1, (n + 1) // 2 + 1) if 2 * L <= n)
    # F_L(c) for all c
    codes = np.arange(q ** m); C = np.array([code_to_class(cd, q, m) for cd in codes])
    F = {}
    for L in range(k + 1, n // 2 + 1):
        sel = comp == L; Ls = L_arr[sel]; ns = nxt[sel]; out = np.zeros(q ** m, dtype=complex)
        for s0 in range(0, q ** m, 512):
            dots = (C[s0:s0 + 512] @ Ls.T) % q
            out[s0:s0 + 512] = (w ** ((-dots - ns[None, :]) % q)).sum(axis=1)
        F[L] = out
    pars_ok = all(abs(np.mean(np.abs(F[L]) ** 2) - sizes[L]) < 1e-6 for L in F)
    res = {}
    bm_bad = 0; b_bad = 0
    for j in j_list:
        D = pair_counts(q, n, m, j)
        # (a)
        for idx, lam in enumerate(lams):
            S, cnt = annihilator_charsum(q, n, m, j, lam); L = comp[idx]
            pred = q ** (j - L) * w ** ((-nxt[idx]) % q) if (L <= j and j + L <= n) else 0
            if abs(S - pred) > 1e-6: bm_bad += 1
        # (b)
        pred = q ** k * (1 + sum(q ** (-L) * F[L] for L in F if L <= min(j, n - j)))
        b_bad += int(np.sum(np.abs(pred - D) > 1e-6))
        res[j] = (float(D.var()), q ** k * (1 - 1 / q) * min(j - k, m - j))
    print("q n m", q, n, m, "k", k, "| sizes ok", size_ok, dict(sorted(sizes.items())), "| parseval ok", pars_ok,
          "| (a) BM mismatches", bm_bad, "| (b) partial-sum mismatches", b_bad, "| var (meas, law):", res)
    return bm_bad + b_bad + (not size_ok) + (not pars_ok)

tot = 0
for (q, n, m, js) in [(3, 7, 5, [3, 4]), (3, 8, 6, [3, 4, 5]), (3, 8, 5, [4]), (3, 9, 7, [3, 4, 5, 6]), (3, 9, 6, [4, 5]),
                      (3, 10, 8, [3, 4, 5, 6, 7]), (3, 10, 7, [4, 5, 6]), (5, 7, 5, [3, 4]), (5, 8, 6, [3, 4, 5]), (5, 8, 5, [4])]:
    tot += run(q, n, m, js)
print("TOTAL failures", tot)
