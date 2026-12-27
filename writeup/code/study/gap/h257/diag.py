#!/usr/bin/env python3
"""Where does the B=1 certificate actually live?  Bucket cells by ell and by the
true model error E_periods = Y*T^2/(x0^2*(x0+T))."""
import json, math, sys
import numpy as np
from mine import cells, shell_mask, certify_block

for e in [int(a) for a in sys.argv[1:]] or [8, 10]:
    Y = 10 ** e
    A = math.isqrt(Y); z = math.ceil(Y ** (1 / 3))
    while z ** 3 < Y: z += 1
    h = math.ceil(math.log(Y))
    cs = cells(Y, z, A)
    xs, mask = shell_mask(Y, z + 1, A, h); off = z + 1
    rows = []
    for (x0, T) in cs:
        if x0 + T - 1 > A: continue
        E = Y * T * T / (x0 * x0 * (x0 + T))
        rows.append((T, E, certify_block(Y, x0, T, h),
                     bool(mask[x0 - off: x0 - off + T].any())))
    T_, E_, C_, NE_ = (np.array([r[i] for r in rows]) for i in range(4))
    emp = ~NE_
    print("Y=1e%d  cells=%d  certified=%d" % (e, len(rows), C_.sum()))
    print("  cells with ell=1: %d (%.3f);  of the certified, ell=1: %d (%.3f)"
          % ((T_ == 1).sum(), (T_ == 1).mean(), (C_ & (T_ == 1)).sum(),
             (C_ & (T_ == 1)).sum() / max(C_.sum(), 1)))
    print("  max ell among certified: %d   (max ell overall: %d)"
          % (T_[C_].max() if C_.any() else -1, T_.max()))
    print("  E_periods: median %.3f   among certified: max %.3f, median %.3f"
          % (np.median(E_), E_[C_].max() if C_.any() else -1,
             np.median(E_[C_]) if C_.any() else -1))
    for lo, hi in ((0, .3), (.3, .5), (.5, .8), (.8, 1.01), (1.01, 99)):
        s = (E_ >= lo) & (E_ < hi) & emp
        print("    E in [%.2f,%.2f): empty blocks %-7d certified %.4f"
              % (lo, hi, s.sum(), (C_ & s).sum() / s.sum() if s.sum() else 0))
