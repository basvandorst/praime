#!/usr/bin/env python3
"""Origin deficit, loop 2: primes with Lambda weights, window [y+1, y+x], W-conditioned HL main term.
E_W(h) = R(h) - sum_a N_a N_{a+h} (W/x)(1-h/x) S_{>W}(h);  e = sum_{h<=H} E_W^2 / D,  D = sum_h sum_n L(n)^2 L(n+h)^2.
Report e for windows k = y/x in a list, at x = 2^j, against far random windows (same x)."""
import numpy as np, sys, math
from sympy import primerange

W = 2310
smallp = [2, 3, 5, 7, 11]

def lam_window(y, x):
    """Lambda(n) for n in [y+1, y+x]."""
    n0 = y + 1
    lam = np.zeros(x)
    lim = int(math.isqrt(y + x)) + 1
    ps = list(primerange(2, lim + 1))
    # primes in window: sieve
    comp = np.zeros(x, dtype=bool)
    for p in ps:
        start = max(p * p, ((n0 + p - 1) // p) * p)
        if start > y + x:
            continue
        comp[start - n0::p] = True
    if n0 <= 1:
        comp[:2 - n0] = True  # 0 and 1 not prime
    lam[~comp] = np.log(np.arange(n0, n0 + x)[~comp])
    # prime powers p^k >= p^2 in window
    for p in ps:
        q = p * p
        while q <= y + x:
            if q >= n0:
                lam[q - n0] = math.log(p)
            q *= p
    return lam

def singular_tail(hs, pmax):
    """prod over primes 13 <= p <= pmax of (1 - nu_p(h)/p)/(1-1/p)^2 for h in hs."""
    logS = np.zeros(len(hs))
    for p in primerange(13, pmax + 1):
        div = (hs % p == 0)
        a = math.log((1 - 1 / p) / (1 - 1 / p) ** 2)
        b = math.log((1 - 2 / p) / (1 - 1 / p) ** 2)
        logS += np.where(div, a, b)
    return np.exp(logS)

def measure(y, x, S_tail, hs):
    lam = lam_window(y, x)
    H = hs[-1]
    L = 1
    while L < 2 * x:
        L <<= 1
    F = np.fft.rfft(lam, L)
    R = np.fft.irfft(F * np.conj(F), L)[:H + 1]
    F2 = np.fft.rfft(lam ** 2, L)
    R2 = np.fft.irfft(F2 * np.conj(F2), L)[:H + 1]
    # class sums mod W
    n = np.arange(y + 1, y + x + 1)
    Na = np.bincount(n % W, weights=lam, minlength=W)
    # class correlation C(h) = sum_a N_a N_{a+h mod W}
    FN = np.fft.fft(Na)
    Cw = np.real(np.fft.ifft(FN * np.conj(FN)))  # circular autocorrelation, index h mod W
    main = Cw[hs % W] * (W / x) * (1 - hs / x) * S_tail
    E = R[hs] - main
    D = float(np.sum(R2[hs]))
    return float(np.sum(E ** 2)) / D, float(np.sum(E)) / math.sqrt(D), D

if __name__ == "__main__":
    j0, j1 = int(sys.argv[1]), int(sys.argv[2])
    ks = [0, 1, 2, 3, 4, 8, 16, 64]
    rng = np.random.default_rng(7)
    print("x  | far mean e (+-se, sd1) | e_k/far for k =", ks)
    rows = {k: [] for k in ks}
    for j in range(j0, j1 + 1):
        x = 1 << j
        H = x // 2
        hs = np.arange(1, H + 1)
        pmax = int(math.sqrt(H)) + 1  # singular-series tail truncated at sqrt(H): error < 1e-3 relative
        S_tail = singular_tail(hs, max(pmax, 200))
        far = []
        for kk in rng.integers(300, 3000, 12):
            far.append(measure(int(kk) * x, x, S_tail, hs)[0])
        fm, fsd = np.mean(far), np.std(far, ddof=1)
        line = f"2^{j:<2d} | {fm:.5f} +- {fsd/math.sqrt(len(far)):.5f} (sd1 {fsd/fm*100:.1f}%) |"
        for k in ks:
            e, se, D = measure(k * x, x, S_tail, hs)
            rows[k].append(e / fm)
            line += f" {e/fm:.4f}"
        print(line, flush=True)
    print("\nacross-octave mean and sd of e_k/far:")
    for k in ks:
        r = np.array(rows[k])
        print(f"k={k:<3d} mean {r.mean():.4f}  sd {r.std(ddof=1):.4f}  n={len(r)}")
