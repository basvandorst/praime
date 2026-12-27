#!/usr/bin/env python3
"""h238 check: the chord-filtered hull of mine.py against the full monotone chain (h199's routine),
and the exact-rational model against the float model, on the top block.  Prints only agreement."""
import math, sys
import numpy as np
from fractions import Fraction
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h238')
from mine import true_vertex_set, model_count, chain_vertices


def full_chain(Y, lo, hi, pad):
    xs = np.arange(lo - pad, hi + pad + 1, dtype=np.int64)
    return chain_vertices(xs, Y // xs + 1)


def exact_model_one(Y, x):
    gam = Fraction(Y, x ** 3); bp = Fraction(Y % (x * x), x * x); al = Fraction(Y % x, x)
    W = int(1.1447 * float(gam) ** (-1 / 3.0)) + 2
    best = None
    for k in range(1, W + 1):
        t = k * bp; t -= math.floor(t)
        v = k * k * gam + min(t, 1 - t)
        if best is None or v < best:
            best = v
    return int(al >= 1 - best)


for Y in [10 ** 8 + 7, 123456789, 10 ** 9 + 13, 2 * 10 ** 9 + 1]:
    A = math.isqrt(Y); X = A // 2
    blk = np.arange(X + 1, A + 1, dtype=np.int64)
    phi, a, al, K1 = model_count(Y, blk)
    Kpre = int(math.ceil(K1.max())) + 2
    Vf, nkeep, nscan = true_vertex_set(Y, X + 1, A, Kpre)
    # full chain over the same scanned range, and over a doubly padded range (global status)
    Vc = full_chain(Y, X + 1, A, Kpre)
    Vw = full_chain(Y, X + 1, A, 6 * Kpre)
    inb = set(blk.tolist())
    s1, s2, s3 = Vf & inb, Vc & inb, Vw & inb
    # exact rational recheck of the float model on near-ties and on mismatches
    tru = np.fromiter((int(x) in s3 for x in blk.tolist()), dtype=bool, count=blk.size)
    cand = np.nonzero((tru != phi) | (np.abs(al - a) < 1e-9))[0]
    bad = 0
    for i in cand.tolist():
        if exact_model_one(Y, int(blk[i])) != int(phi[i]):
            bad += 1
    print(f"Y={Y} |B|={blk.size} Kpre={Kpre} filtered={len(s1)} fullchain={len(s2)} wide={len(s3)} "
          f"filter==chain:{s1 == s2} chain==wide:{s2 == s3} keep_frac={nkeep/nscan:.4f} "
          f"float_vs_exact_model_disagreements={bad}/{cand.size}")
