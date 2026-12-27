#!/usr/bin/env python3
"""h238 follow-up (unregistered): is the spoiled column the divisor column itself?
For every pair (Y, x) with x | Y, x in the top block: is x a true hull vertex?  Is Phi_x = 0?"""
import math, sys
import numpy as np
from sympy import factorint
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h238')
from mine import true_vertex_set, model_count

rng = np.random.default_rng(4242)
for Ye, npts in [(8, 1500), (10, 400)]:
    Y0 = 10 ** Ye; tot = v_at = phi_at = mis_at = mis_all = 0
    for _ in range(npts):
        Y = int(Y0 + rng.integers(0, 10 ** (Ye - 1)))
        A = math.isqrt(Y); X = A // 2
        blk = np.arange(X + 1, A + 1, dtype=np.int64)
        phi, a, al, K1 = model_count(Y, blk)
        Kpre = int(math.ceil(K1.max())) + 2
        Vset, _, _ = true_vertex_set(Y, X + 1, A, Kpre)
        tru = np.fromiter((int(x) in Vset for x in blk.tolist()), dtype=bool, count=blk.size)
        mis_all += int((tru != phi).sum())
        f = factorint(Y); divs = [1]
        for p, e in f.items():
            divs = [d * p ** i for d in divs for i in range(e + 1)]
        for d in divs:
            if X < d <= A:
                i = d - X - 1
                tot += 1; v_at += int(tru[i]); phi_at += int(phi[i]); mis_at += int(tru[i] != phi[i])
    print(f"1e{Ye}: exact divisors of Y in the block: {tot} over {npts} Y;  "
          f"true vertex there {v_at} ({v_at/tot:.4f});  Phi=1 there {phi_at};  "
          f"mismatched there {mis_at} ({mis_at/tot:.4f});  all mismatches {mis_all};  "
          f"share of mismatches sitting exactly at a divisor: {mis_at/mis_all:.4f}")
