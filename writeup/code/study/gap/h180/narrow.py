#!/usr/bin/env python3
"""h180: the narrow-passage sum at Y = 1e10.  Exact passages (k, n, j), passage sums B,
first-harmonic term T1, geometric sums G_1, the per-k random-regime test, trivial bounds."""
import sys, json, math
import numpy as np

Y = 10**10
out = {}
for X in (63096, 100000):
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    x2 = xs * xs
    alpha = (Y % xs) / xs                      # {Y/x}, exact
    beta = (Y % x2) / x2                       # {Y/x^2}, exact
    gamma = Y / xs.astype(np.float64) ** 3
    W = int(1.145 * gamma.min() ** (-1 / 3)) + 2
    ks = np.arange(1, W + 1, dtype=np.float64)
    # minimiser of k^2 gamma + ||k beta||
    kb = np.outer(beta, ks)
    val = np.outer(gamma, ks * ks) + np.abs(kb - np.rint(kb))
    kmin = np.argmin(val, axis=1)
    mn = val[np.arange(len(xs)), kmin]
    k = kmin + 1
    a = 1.0 - mn
    # tilted term psi(Y/x - a) with psi(u) = {u} - 1/2 (h177 sign)
    u = alpha - a
    psi = (u - np.floor(u)) - 0.5
    kbeta = k * beta
    j = np.rint(kbeta).astype(np.int64) % k
    n = np.rint(Y / x2.astype(np.float64) - j / k).astype(np.int64)
    key = (k.astype(np.int64) * 10**12 + n * 10**6 + j)
    uniq, inv = np.unique(key, return_inverse=True)
    npass = len(uniq)
    B = np.bincount(inv, weights=psi, minlength=npass)
    cnt = np.bincount(inv, minlength=npass)
    kk = (uniq // 10**12).astype(np.int64)
    nn = ((uniq // 10**6) % 10**6).astype(np.int64)
    jj = (uniq % 10**6).astype(np.int64)
    # passage centre gamma and the narrow threshold
    xc = np.bincount(inv, weights=xs.astype(np.float64), minlength=npass) / cnt
    gpass = Y / xc**3
    k1 = 0.44 * gpass ** (-1 / 6)
    narrow = kk > k1
    # Voronoi phase c0 and G_1 = sum_x e(-j x/k)
    L = (nn * kk + jj) / kk
    c0 = np.mod(2.0 * np.sqrt(Y * L), 1.0)
    ph = -2 * np.pi * (jj[inv] * (xs % kk[inv])) / kk[inv]
    G1 = np.bincount(inv, weights=np.cos(ph), minlength=npass) + 1j * np.bincount(inv, weights=np.sin(ph), minlength=npass)
    T1 = -(1 / np.pi) * np.imag(np.exp(2j * np.pi * c0) * G1)
    # also m = 2 term for the decomposition
    ph2 = 2 * ph
    G2 = np.bincount(inv, weights=np.cos(ph2), minlength=npass) + 1j * np.bincount(inv, weights=np.sin(ph2), minlength=npass)
    T2 = -(1 / (2 * np.pi)) * np.imag(np.exp(4j * np.pi * c0) * G2)
    gc = Y / (1.5 * X) ** 3
    K0 = 1.14 * gc ** (-1 / 3)
    res = dict(X=X, npoints=int(len(xs)), W=W, K0=K0, k1_centre=float(0.44 * gc ** (-1 / 6)),
               npass=int(npass), n_narrow=int(narrow.sum()), Y13=Y ** (1 / 3),
               C_tilt=float(psi.sum()), sumB_check=float(B.sum()),
               narrow_net=float(B[narrow].sum()), narrow_sumabs=float(np.abs(B[narrow]).sum()),
               narrow_sumsq=float((B[narrow] ** 2).sum()), narrow_rms=float(np.sqrt((B[narrow] ** 2).mean())),
               resolved_net=float(B[~narrow].sum()), resolved_sumabs=float(np.abs(B[~narrow]).sum()),
               T1_sumsq_narrow=float((T1[narrow] ** 2).sum()), T2_sumsq_narrow=float((T2[narrow] ** 2).sum()),
               T1_net_narrow=float(T1[narrow].sum()), resid_sumsq_narrow=float(((B - T1)[narrow] ** 2).sum()),
               block_mean=0.48 * Y ** (1 / 3))
    # by k-range
    byk = {}
    for lo, hi in ((1, 1), (2, 3), (4, 8), (9, 20), (21, 50), (51, 100), (101, 400)):
        sel = (kk >= lo) & (kk <= hi)
        if sel.any():
            byk[f"{lo}-{hi}"] = dict(passages=int(sel.sum()), points=int(cnt[sel].sum()), net=float(B[sel].sum()),
                                     sumabs=float(np.abs(B[sel]).sum()), rms=float(np.sqrt((B[sel] ** 2).mean())),
                                     narrow_frac=float(narrow[sel].mean()), meanlen=float(cnt[sel].mean()))
    res['by_k'] = byk
    # P1: random-regime test per k
    p1 = []
    for kv in range(int(K0 / 4), int(3 * K0 / 4) + 1):
        sel = (kk == kv) & narrow
        if sel.sum() >= 5:
            Sk = np.sum(np.exp(2j * np.pi * c0[sel]) * G1[sel])
            den = math.sqrt(float(np.sum(np.abs(G1[sel]) ** 2)))
            p1.append(dict(k=kv, npass=int(sel.sum()), ratio=float(abs(Sk) / den) if den > 0 else None, den=den))
    ratios = np.array([p['ratio'] for p in p1 if p['ratio'] is not None])
    res['P1'] = dict(n_k=len(ratios), frac_in_03_3=float(np.mean((ratios >= 0.3) & (ratios <= 3))) if len(ratios) else None,
                     median=float(np.median(ratios)) if len(ratios) else None, detail=p1)
    out[str(X)] = res
    print(json.dumps({kk_: v for kk_, v in res.items() if kk_ not in ('by_k', 'P1')}, indent=1))
    print('by_k', json.dumps(byk, indent=1))
    print('P1', res['P1']['n_k'], res['P1']['frac_in_03_3'], res['P1']['median'])
    sys.stdout.flush()
json.dump(out, open('narrow.json', 'w'), indent=1)
