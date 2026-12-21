#!/usr/bin/env python3
"""Rigidity of the window's prime counts per class mod W, as a function of k = y/x.
R(k) = mean over coprime classes a of (N_a - x/phi(W))^2  /  model variance,
model (independent Poisson-like weights, HL density): Var N_a = sum_{n in window, n=a mod W} [ (W/phi W) ln n - (W/phi W)^2 ].
Compare the profile 1 - R(k) with the measured deficit profile eps/eps0 of block 7."""
import numpy as np, sys, math
sys.path.insert(0, '.')
from origin2 import lam_window
from sympy import totient

W = 2310
phiW = int(totient(W))
cop = np.array([a for a in range(W) if math.gcd(a, W) == 1])

def rigidity(y, x):
    lam = lam_window(y, x)
    n = np.arange(y + 1, y + x + 1)
    Na = np.bincount(n % W, weights=lam, minlength=W)[cop]
    # model variance per class, averaged over classes
    r = W / phiW
    logn = np.log(n.astype(np.float64))
    mv = (r * logn.sum() - r * r * x) / phiW  # per class
    act = np.mean((Na - x / phiW) ** 2)
    return act / mv, act, mv, Na.sum()

if __name__ == "__main__":
    j0, j1 = int(sys.argv[1]), int(sys.argv[2])
    ks = [0, 0.125, 0.25, 0.5, 1, 2, 3, 4, 8, 16, 64, 256, 1024, 4096, 16384]
    out = {k: [] for k in ks}
    for j in range(j0, j1 + 1):
        x = 1 << j
        line = f"2^{j}:"
        for k in ks:
            R, act, mv, tot = rigidity(int(k * x), x)
            out[k].append(R)
            line += f" {R:.3f}"
        print(line, flush=True)
    print("\nk      mean R   sd/sqrt(n)   (1-R)")
    for k in ks:
        a = np.array(out[k])
        print(f"{k:<7g} {a.mean():.3f}   {a.std(ddof=1)/math.sqrt(len(a)):.3f}      {1-a.mean():.3f}")
