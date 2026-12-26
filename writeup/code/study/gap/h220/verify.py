#!/usr/bin/env python3
"""h220 verification of the run bound, written from scratch (no reuse of bands.py).

Checks, at every sampled Y:
  (1) runs partition the narrow set: sum B_run == sum B_pass == C_nar (machine precision);
  (2) sum|B_run| >= |C_nar| pointwise (it is a valid trivial bound);
  (3) sum|B_run| <= sum|B_pass| pointwise (the run bound is never worse);
  (4) the scaling of sum|B_run|/mu, the run count and the mass per run.
Independent minimiser: brute force over k with a generous cap, integer-exact, no core.py.

Usage: verify.py Y nY seed out.json
"""
import sys, json, math
import numpy as np


def minim_bf(Y, xs, x2, kmax):
    """Brute-force exact minimiser b_x = min_k (k^2 gamma + ||k beta'||), integer-exact."""
    xf = xs.astype(np.float64)
    g = Y / xf ** 3.0
    r = Y % x2
    best = np.full(xs.shape, np.inf)
    kb = np.zeros(xs.shape, dtype=np.int64)
    for k in range(1, kmax + 1):
        t = ((k * r) % x2) / x2.astype(np.float64)
        val = (k * k) * g + np.minimum(t, 1.0 - t)
        upd = val < best
        best = np.where(upd, val, best)
        kb = np.where(upd, k, kb)
    # guarantee: any k with k^2 gamma >= best cannot win; check the cap sufficed
    ok = bool(np.all((kmax * kmax) * g >= best))
    return 1.0 - best, kb, g, (Y % xs) / xf, ok


def main():
    Yc, nY, seed, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    X = int(math.isqrt(Yc) // 2)
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    x2 = xs * xs
    kmax = int(3.0 * 1.1447 * (Yc / (X + 1.0) ** 3) ** (-1 / 3)) + 8
    rng = np.random.default_rng(seed)
    Ys = np.unique(rng.integers(Yc, Yc + int(0.2 * Yc), size=nY))
    worst_part, min_slack_bound, max_run_over_pass, capfail = 0.0, 1e9, 0.0, 0
    Ap, Ar, MU, NRUN, NPASS = [], [], [], [], []
    for Y in Ys:
        Y = int(Y)
        a, k, g, alpha, ok = minim_bf(Y, xs, x2, kmax)
        if not ok:
            capfail += 1
        t = alpha - a
        psi = (t - np.floor(t)) - 0.5
        ind = alpha >= a
        nar = k > 0.44 * g ** (-1 / 6)
        if not nar.any():
            continue
        kn, xn, psin = k[nar], xs[nar], psi[nar]
        rn = Y % x2[nar]
        jn = np.rint(kn * rn / x2[nar].astype(np.float64)).astype(np.int64) % kn
        nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64)
        gap = np.diff(xn) != 1
        newp = np.ones(xn.size, bool)
        newp[1:] = (kn[1:] != kn[:-1]) | (nn[1:] != nn[:-1]) | (jn[1:] != jn[:-1]) | gap
        newr = np.ones(xn.size, bool)
        newr[1:] = gap
        Bp = np.add.reduceat(psin, np.flatnonzero(newp))
        Br = np.add.reduceat(psin, np.flatnonzero(newr))
        Cnar = float(psin.sum())
        worst_part = max(worst_part, abs(float(Br.sum()) - Cnar), abs(float(Bp.sum()) - Cnar))
        min_slack_bound = min(min_slack_bound, float(np.abs(Br).sum()) - abs(Cnar))
        max_run_over_pass = max(max_run_over_pass,
                                float(np.abs(Br).sum()) / float(np.abs(Bp).sum()))
        Ap.append(float(np.abs(Bp).sum())); Ar.append(float(np.abs(Br).sum()))
        MU.append(float(ind.sum())); NRUN.append(float(Br.size)); NPASS.append(float(Bp.size))
    Ap, Ar, MU = np.array(Ap), np.array(Ar), np.array(MU)
    NRUN, NPASS = np.array(NRUN), np.array(NPASS)
    n = Ap.size
    K0 = 1.1447 * (Yc / (X + 1.0) ** 3) ** (-1 / 3)
    res = dict(Y=Yc, X=X, nY=n, kmax=kmax, cap_failures=capfail,
               K0_foot=round(K0, 4), lnK0=round(math.log(K0), 4),
               partition_residual=worst_part,
               min_slack_runbound_minus_truth=round(min_slack_bound, 6),
               max_runbound_over_passbound=round(max_run_over_pass, 4),
               A_run_over_mu=[round(float((Ar / MU).mean()), 5),
                              round(float((Ar / MU).std(ddof=1) / math.sqrt(n)), 5)],
               A_pass_over_mu=[round(float((Ap / MU).mean()), 5),
                               round(float((Ap / MU).std(ddof=1) / math.sqrt(n)), 5)],
               A_run_over_mu_lnK0=round(float((Ar / MU).mean() / math.log(K0)), 5),
               A_pass_over_mu_lnK0=round(float((Ap / MU).mean() / math.log(K0)), 5),
               runs=round(float(NRUN.mean()), 2), passages=round(float(NPASS.mean()), 2),
               runs_over_Y13=round(float(NRUN.mean() / Yc ** (1 / 3)), 5),
               runs_times_lnK0_over_Y13=round(float(NRUN.mean() * math.log(K0) / Yc ** (1 / 3)), 5),
               mass_per_run=round(float((Ar / NRUN).mean()), 4),
               mass_per_run_over_lnK0=round(float((Ar / NRUN).mean() / math.log(K0)), 4))
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res, indent=1))


main()
