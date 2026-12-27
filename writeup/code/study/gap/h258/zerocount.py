"""P4: test the recalled zero-counting bound #zeros in [0,L] <= D - 1 + T*L/pi
for real exponential sums with frequencies |gamma| <= T (span 2T)."""
import json
import numpy as np

rng = np.random.default_rng(20261227)

def count_zeros(f, L, n=400001):
    u = np.linspace(0.0, L, n)
    v = f(u)
    s = np.sign(v)
    return int(np.sum(s[:-1] * s[1:] < 0))

def trial(m, T, L):
    sig = rng.uniform(-1, 1, m)
    gam = rng.uniform(-T, T, m)
    a = rng.normal(0, 1, m)
    ph = rng.uniform(0, 2 * np.pi, m)
    f = lambda u: np.sum(a[:, None] * np.exp(sig[:, None] * u[None, :])
                         * np.cos(gam[:, None] * u[None, :] + ph[:, None]), axis=0)
    z = count_zeros(f, L)
    D = 2 * m                      # real form: frequencies +-gamma_j, D terms
    bound = D - 1 + T * L / np.pi
    return z, bound

if __name__ == "__main__":
    out = []; viol = 0
    for m in (2, 5, 10, 20):
        for T in (1.0, 5.0, 25.0, 100.0):
            for L in (1.0, 5.0):
                for _ in range(5):
                    z, b = trial(m, T, L)
                    out.append(dict(m=m, T=T, L=L, zeros=z, bound=round(b, 2)))
                    if z > b + 1e-9:
                        viol += 1
    print("trials:", len(out), " violations of  #zeros <= 2m - 1 + T L / pi :", viol)
    worst = max(out, key=lambda r: r["zeros"] / r["bound"])
    print("tightest case:", worst, " ratio=%.3f" % (worst["zeros"] / worst["bound"]))
    json.dump(dict(violations=viol, trials=len(out), rows=out), open("zerocount.json", "w"), indent=1)
