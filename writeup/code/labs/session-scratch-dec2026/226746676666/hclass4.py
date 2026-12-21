#!/usr/bin/env python3
"""Controls on the class fingerprint at x = 2^j, Lambda weights (mode primes) or random sieve (mode null).
Ratios of residual variance v (per class, normalised by D) for:
  r3: 3|h vs 3nh         r4: 4|h vs h=2 mod 4 (same S: control)     r9: 9|h vs 3||h (same S: control)
  rS: top S-quartile vs bottom S-quartile among 3nh and 5nh and 7nh (S from primes >= 11 only)
  r11: 11|h vs 11nh      r13: 13|h vs 13nh
"""
import numpy as np, sys, math
sys.path.insert(0, '.')
from origin2 import lam_window, singular_tail
from hclass3 import resid, tail_z
from sympy import primerange

def ratios(E, D, hs, S_tail):
    even = hs % 2 == 0
    def v(m):
        Ec = E[m]; return ((Ec - Ec.mean()) ** 2).sum() / D[m].sum()
    out = {}
    out['r3'] = v(even & (hs % 3 == 0)) / v(even & (hs % 3 != 0))
    out['r4'] = v(hs % 4 == 0) / v(hs % 4 == 2)
    out['r9'] = v(even & (hs % 9 == 0)) / v(even & (hs % 3 == 0) & (hs % 9 != 0))
    out['r11'] = v(even & (hs % 11 == 0)) / v(even & (hs % 11 != 0))
    out['r13'] = v(even & (hs % 13 == 0)) / v(even & (hs % 13 != 0))
    base = even & (hs % 3 != 0) & (hs % 5 != 0) & (hs % 7 != 0)
    q1, q3 = np.percentile(S_tail[base], [25, 75])
    out['rS'] = v(base & (S_tail >= q3)) / v(base & (S_tail <= q1))
    return out

if __name__ == "__main__":
    mode = sys.argv[1]; j = int(sys.argv[2]); x = 1 << j; H = x // 2; hs = np.arange(1, H + 1)
    keys = ['r3', 'r4', 'r9', 'r11', 'r13', 'rS']
    print(f"x=2^{j} mode={mode}   " + '   '.join(keys))
    if mode == 'primes':
        S = singular_tail(hs, max(int(math.sqrt(H)) + 1, 200))
        for a in sys.argv[3:]:
            y0 = int(float(a[2:]) * x) if a.startswith('k:') else int(float(a))
            E, D = resid(lam_window(y0, x), y0, x, hs, S)
            o = ratios(E, D, hs, S)
            rho = math.sqrt(H * x / D.sum())
            print(f"{a:<14s} " + ' '.join(f"{o[k]:.4f}" for k in keys) + f"   rho_eff={rho:.5f} 1/rho={1/rho:.2f}", flush=True)
    else:
        z, nreal = int(sys.argv[3]), int(sys.argv[4]); S = tail_z(hs, z)
        odd_p = list(primerange(3, z + 1)); rng = np.random.default_rng(23)
        n = np.arange(1, x + 1); acc = []
        for r in range(nreal):
            s = (n & 1).astype(bool)
            for p in odd_p: s &= (n % p != rng.integers(0, p))
            E, D = resid(s.astype(np.float64), 0, x, hs, S)
            o = ratios(E, D, hs, S); acc.append([o[k] for k in keys])
        acc = np.array(acc)
        rho = 0.5
        for p in odd_p: rho *= (1 - 1 / p)
        print(f"null z={z} rho={rho:.5f} 1/rho={1/rho:.2f} n={nreal}: " + ' '.join(f"{acc[:,i].mean():.4f}+-{acc[:,i].std(ddof=1):.4f}" for i in range(len(keys))))
