import sys, math
from kt import I
from cv import load
A = [1, 2.0, 4.0, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063]
for path in sys.argv[1:]:
    rows = load(path)
    D = rows[0][1]
    Phi = 2 ** D - 1
    nu = V = 0; mus = {}
    out = []
    for k in range(D, D + 8):
        j = k - D
        mu = (I(k) - (1 if j == 0 else 0)) / Phi
        mus[k] = mu; nu += mu; V += mu * (1 - A[j] / k)
        for k0 in range(D, k): V -= 2 * mus[k0] * (A[j + 1] - A[j]) / k
        p = 1 - V / nu
        sk_bin = (1 - 2 * p) / math.sqrt(V)
        sk_poi = 1 / math.sqrt(V)
        vals = [r[4][j] for r in rows if r[4][j] == r[4][j]]
        if len(vals) < len(rows): break
        sk = sum(vals) / len(vals)
        out.append(f"j{j}: obs {sk:.4f} binom {sk_bin:.4f} (nu {nu:.2f} V {V:.2f})")
    print(D, '; '.join(out))
