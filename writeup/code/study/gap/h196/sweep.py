#!/usr/bin/env python3
"""h196 loop 1203-1206: function-field analogue of the hull statistic, ALL Y.

F_p[t], p prime.  Y monic of degree 2n, x monic of degree d (the 'band' is
2n/3 < d <= n).  Y = Q x + r, deg r < d.  {Y/x} = r/x, whose top coefficient
is the coefficient of t^(d-1) of r.  N(Y; d, m) = #{x : deg(Y mod x) <= d-m}
= #{(x,Q) : deg(Y - Qx) <= d-m} = lattice points within q^(d-m) of the
hyperbola Qx = Y (analogue of the thin-neighbourhood count).  Mean q^(d-m+1).
S_1(Y) = sum_x psi(Y/x) = sum_x e(tr(coeff_{d-1}(Y mod x))/p).
Y enters only through its top L = 2n-d+m coefficients, so one histogram over
all (x,Q) products gives every Y at once.
"""
import sys, json, itertools, math, time
import numpy as np

def run(p, n2, d, mmax=3):
    n = n2 // 2
    L = n2 - d + mmax            # number of top coefficients kept (leading incl.)
    nQ = n2 - d
    # all monic Q of degree nQ: rows of coefficients, index 0 = constant term
    Qs = np.array(list(itertools.product(range(p), repeat=nQ)), dtype=np.int64)  # q^nQ x nQ
    Qs = np.concatenate([Qs, np.ones((len(Qs), 1), dtype=np.int64)], axis=1)      # degree nQ, monic
    ncls = p ** (L - 1)
    hist = np.zeros(ncls, dtype=np.int64)
    # class index of a product Z (degree n2, monic): top L coefficients below the leading one
    # coefficients z_{n2-1}, ..., z_{n2-L+1}  (L-1 of them), base-p index
    weights = p ** np.arange(L - 2, -1, -1, dtype=np.int64)  # most significant first
    prod = np.zeros((len(Qs), n2 + 1), dtype=np.int64)
    for xs in itertools.product(range(p), repeat=d):
        x = list(xs) + [1]
        prod[:] = 0
        for i, xi in enumerate(x):
            if xi:
                prod[:, i:i + nQ + 1] += xi * Qs
        prod %= p
        top = prod[:, n2 - 1:n2 - L:-1] if L > 1 else prod[:, n2:n2]
        # top has columns z_{n2-1} ... z_{n2-L+1}
        idx = top @ weights
        hist += np.bincount(idx, minlength=ncls)
    return hist, L

def stats(p, n2, d, mmax, hist, L):
    out = {}
    # N(Y; d, m) for m = 1..mmax: sum hist over the lower (mmax - m) coefficients
    for m in range(1, mmax + 1):
        k = mmax - m
        Nm = hist.reshape(-1, p ** k).sum(axis=1) if k > 0 else hist
        mu = p ** (d - m + 1)
        dev = Nm - mu
        var = float((dev.astype(float) ** 2).mean())
        out[f'm{m}'] = dict(mean_expected=mu, mean=float(Nm.mean()), var=var,
                            var_over_mean=var / mu, max_abs_dev=int(np.abs(dev).max()),
                            max_dev_over_sqrtmean=float(np.abs(dev).max() / math.sqrt(mu)),
                            max_dev_over_sd=float(np.abs(dev).max() / math.sqrt(var)) if var > 0 else None,
                            gauss_extreme=math.sqrt(2 * math.log(len(Nm))), nclasses=len(Nm))
    # S_1: level m=2 counts N_2(class1, c) for c in F_p (c = coefficient t^(d-1) of Y mod x,
    # i.e. coefficient z_{d-1} of the product in position L index... the (2n-d+2)-th top coeff)
    k = mmax - 2
    N2 = hist.reshape(-1, p, p ** k).sum(axis=2) if k > 0 else hist.reshape(-1, p)
    roots = np.exp(-2j * np.pi * np.arange(p) / p)   # e(-c/p), trace = identity for prime field
    S1 = N2 @ roots
    a = np.abs(S1)
    out['S1'] = dict(mean_sq=float((a ** 2).mean()), q_d=p ** d, mean_sq_over_qd=float((a ** 2).mean() / p ** d),
                     max=float(a.max()), max_over_sqrt_qd=float(a.max() / p ** (d / 2)),
                     max_over_qd=float(a.max() / p ** d), gauss_extreme_cplx=math.sqrt(math.log(len(a))),
                     frac_above_3sqrt=float((a > 3 * p ** (d / 2)).mean()), nclasses=len(a))
    # argmax class of S1 (top coefficients of Y)
    j = int(a.argmax())
    digits = []
    for _ in range(L - 2):
        digits.append(j % p); j //= p
    out['S1']['argmax_top_coeffs_desc'] = digits[::-1]
    return out

if __name__ == '__main__':
    cases = [(2, 10, 5), (2, 12, 6), (2, 14, 7), (2, 16, 8), (2, 18, 9), (2, 20, 10), (2, 20, 8), (2, 20, 7),
             (3, 8, 4), (3, 10, 5), (3, 12, 6), (3, 12, 5), (3, 14, 7), (3, 14, 6), (3, 16, 8),
             (5, 6, 3), (5, 8, 4), (5, 10, 5), (5, 10, 4), (5, 12, 6)]
    res = []
    for p, n2, d in cases:
        t0 = time.time()
        hist, L = run(p, n2, d)
        assert hist.sum() == p ** n2
        s = stats(p, n2, d, 3, hist, L)
        s.update(p=p, n2=n2, d=d, secs=round(time.time() - t0, 1))
        res.append(s)
        m2, m3, S1 = s['m2'], s['m3'], s['S1']
        print(f"p={p} 2n={n2} d={d}  classes(m=2)={m2['nclasses']}  "
              f"N2: var/mean={m2['var_over_mean']:.3f} maxdev/sqrt(mean)={m2['max_dev_over_sqrtmean']:.2f} "
              f"maxdev/sd={m2['max_dev_over_sd']:.2f} (gauss {m2['gauss_extreme']:.2f})  "
              f"N3: var/mean={m3['var_over_mean']:.3f} maxdev/sd={m3['max_dev_over_sd']:.2f}  "
              f"S1: E|S|^2/q^d={S1['mean_sq_over_qd']:.4f} max/sqrt(q^d)={S1['max_over_sqrt_qd']:.2f} "
              f"max/q^d={S1['max_over_qd']:.3f} argmax={S1['argmax_top_coeffs_desc']}  {s['secs']}s", flush=True)
    json.dump(res, open(sys.argv[1] if len(sys.argv) > 1 else 'sweep.json', 'w'), indent=1)
