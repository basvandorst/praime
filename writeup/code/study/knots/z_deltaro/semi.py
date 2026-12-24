import numpy as np, sys
from sympy import jacobi_symbol, factorint
tag = sys.argv[1]
d = np.load(f"permean_{tag}.npz"); js, c, csq, isp, semi, smallest = d["js"], d["c"], d["csq"], d["isp"], d["semi"], d["smallest"]
K = int(d["K"]); rest = c - csq
print(f"[{tag}] primes: rest mean {rest[isp].mean():.5f} median {np.median(rest[isp]):.5f} sd {rest[isp].std():.5f}  (K={K}; in signs: mean*K={rest[isp].mean()*K:.1f}, sd*K={rest[isp].std()*K:.0f})")
r = rest[semi]; print(f"semiprimes: n={semi.sum()} rest mean {r.mean():.5f} median {np.median(r):.5f} sd {r.std():.5f} frac>0 {np.mean(r>0):.2f}")
rows = []
for j, rr in zip(js[semi], r):
    f = sorted(factorint(int(j)).keys()); p, q = f[0], f[1]
    rows.append((int(j), p, q, int(jacobi_symbol(p, q)), int(jacobi_symbol(q, p)), int(j) % 8, rr))
rows = np.array(rows, dtype=float)
for name, col in (("(p/q)", 3), ("(q/p)", 4)):
    for v in (1, -1):
        m = rows[:, col] == v; print(f"  {name}={v:+d}: n={m.sum():3.0f} mean rest {rows[m, 6].mean():.4f} (*K {rows[m,6].mean()*K:.0f})")
for v in (1, 5):
    m = rows[:, 5] == v; print(f"  N mod 8 = {v}: n={m.sum():3.0f} mean rest {rows[m,6].mean():.4f}")
# p mod 4 class
for v in (1, 3):
    m = (rows[:, 1] % 4) == v; print(f"  p = {v} mod 4: n={m.sum():3.0f} mean rest {rows[m,6].mean():.4f}")
# dependence on p (smaller factor)
for lo, hi in ((499, 560), (560, 620), (620, 700), (700, 900)):
    m = (rows[:, 1] >= lo) & (rows[:, 1] < hi); print(f"  p in [{lo},{hi}): n={m.sum():3.0f} mean rest {rows[m,6].mean() if m.sum() else 0:.4f}  mean q {rows[m,2].mean() if m.sum() else 0:.0f}")
# also N with exactly one small factor etc: rest by smallest prime factor bucket (non-prime N)
for lo, hi in ((3, 4), (5, 8), (11, 30), (31, 100), (101, 300), (301, 499)):
    m = (~isp) & (smallest >= lo) & (smallest <= hi); print(f"  composite N, spf in [{lo},{hi}]: n={m.sum():6d} mean rest {rest[m].mean():.5f}")
np.save(f"semirows_{tag}.npy", rows)
