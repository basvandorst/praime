# Check: D_j(c) = q^{k-j} sum_lambda psi(-lambda.c) N_j(lambda), N_j = annihilator count (Fourier dual of the pair count),
# and N_j(lambda) as a function of the linear complexity of the padded sequence.
import numpy as np, itertools, sys, cmath, collections
from core import *

def run(q, n, m, j):
    k = n - m
    D = pair_counts(q, n, m, j)
    lams = list(itertools.product(range(q), repeat=m))
    SC = [annihilator_charsum(q, n, m, j, lam) for lam in lams]; N = np.array([s for s, _ in SC]); Ncount = np.array([c for _, c in SC])
    # Fourier: D(c) = q^{k-j} sum_lam e(-lam.c/q) N(lam)   (psi(x) = exp(2 pi i x / q))
    L = np.array(lams); w = np.exp(-2j * np.pi / q)
    bad = 0; maxerr = 0
    for code in range(q ** m):
        c = np.array(code_to_class(code, q, m))
        dots = (L @ c) % q
        val = (q ** (k - j)) * np.sum(N * w ** dots)
        err = abs(val - D[code]); maxerr = max(maxerr, err)
        if err > 1e-6: bad += 1
    # N as function of linear complexity of padded sequence (zeros then lambda, low index = position n-m.. : sequence
    # s_i = lam_full[i], i = 0..n-1)
    groups = collections.defaultdict(set)
    for lam, Nv in zip(lams, N):  # character sums
        lam_full = [0] * n
        for idx, i in enumerate(range(n - 1, n - m - 1, -1)): lam_full[i] = lam[idx]
        prof = linear_complexity_profile(lam_full, q)
        groups[prof[-1]].add(complex(round(Nv.real, 6), round(Nv.imag, 6)))
    print("q n m j", q, n, m, j, "fourier failures", bad, "maxerr %.2e" % maxerr,
          "| N_j by final complexity L:", {L_: sorted(v, key=lambda z: (z.real, z.imag)) for L_, v in sorted(groups.items())})
    return bad

if __name__ == "__main__":
    tot = 0
    for args in [(3, 6, 4, 3), (3, 7, 5, 3), (3, 7, 5, 4), (3, 8, 6, 4), (3, 8, 5, 4), (3, 8, 6, 3), (5, 6, 4, 3), (5, 7, 5, 3), (3, 9, 7, 4), (3, 9, 7, 5)]:
        tot += run(*args)
    print("TOTAL fourier failures", tot)
