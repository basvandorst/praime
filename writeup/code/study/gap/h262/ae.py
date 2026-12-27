"""Idea 39, P2/P3/P7: exact simulation of amplitude estimation on real prime windows.

Amplitude estimation runs phase estimation with M points on the Grover operator Q,
whose eigenvalues on the relevant 2-dimensional subspace are exp(+-2 i theta) with
sin^2(theta) = a = t/N; the starting state has weight 1/2 on each eigenvector.
So the measured y in {0,...,M-1} has the exact distribution

    Pr[y] = (1/2) D(phi_+ - y/M) + (1/2) D(phi_- - y/M),
    D(delta) = sin^2(pi M delta) / (M^2 sin^2(pi delta)),  D(0) = 1,

with phi_+ = theta/pi and phi_- = 1 - theta/pi.  Note sin^2(pi M (phi - y/M))
= sin^2(pi M phi), independent of y, so each kernel costs O(M) to tabulate.

The estimator is  t~ = round(N sin^2(pi y / M)); both eigenphases give the same
t~ because sin^2(pi (M-y)/M) = sin^2(pi y / M).

M_min = least M with Pr[t~ = t] >= 8/pi^2 (BHMT's k = 1 guarantee).

The prime counts t are exact integers (gmpy2/sympy primality, no float).
The probabilities are analytic quantities, computed in float64; no floor or
divisibility decision is taken on a float.
"""
import json
import math
import sys

import numpy as np
from sympy import isprime

THRESH = 8.0 / math.pi**2          # 0.81056946...


def window_count(p0, h):
    """Exact number of primes in (p0, p0+h], as an integer."""
    return sum(1 for n in range(p0 + 1, p0 + h + 1) if isprime(n))


def prob_exact(M, theta, N, t):
    """Pr[ round(N sin^2(pi y / M)) == t ] for amplitude estimation with M calls."""
    y = np.arange(M)
    est = np.rint(N * np.sin(np.pi * y / M) ** 2).astype(np.int64)
    hit = est == t
    if not hit.any():
        return 0.0
    tot = 0.0
    for phi in (theta / np.pi, 1.0 - theta / np.pi):
        delta = phi - y / M
        s = np.sin(np.pi * delta)
        num = math.sin(math.pi * M * phi) ** 2
        with np.errstate(divide='ignore', invalid='ignore'):
            D = num / (M**2 * s**2)
        # delta an exact integer => that outcome carries the whole branch
        zero = np.abs(s) < 1e-13
        if zero.any():
            D = np.zeros(M)
            D[zero] = 1.0 / zero.sum()
        tot += 0.5 * float(D[hit].sum())
    return tot


def m_min(theta, N, t, cap_factor=3.0, stable=4):
    """Least M with Pr[t~ = t] >= 8/pi^2 (registered definition), and the least M
    from which the condition holds for `stable` consecutive values (robustness:
    at small M the estimator is coarse and can hit t by accident)."""
    cap = int(cap_factor * N) + 10
    first = None
    run_start = None
    run_len = 0
    pr_first = None
    for M in range(2, cap + 1):
        ok = prob_exact(M, theta, N, t) >= THRESH
        if ok and first is None:
            first = M
            pr_first = prob_exact(M, theta, N, t)
        if ok:
            if run_len == 0:
                run_start = M
            run_len += 1
            if run_len >= stable:
                return first, pr_first, run_start
        else:
            run_len = 0
    return first, pr_first, None


def scan(theta, N, t, upto):
    """ok[M] for M = 2..upto, ok = (Pr[t~ = t] >= 8/pi^2)."""
    return np.array([prob_exact(M, theta, N, t) >= THRESH
                     for M in range(2, upto + 1)], dtype=bool)


def run(p0, h, label):
    t = window_count(p0, h)
    N = h
    a = t / N
    theta = math.asin(math.sqrt(a))
    g = math.sqrt(t * (N - t))
    # resolution floor: consecutive estimator grid points differ by
    # 2 pi sqrt(t(N-t)) / M in t-units; below M = 2 pi g the grid cannot
    # separate t from t+-1 and any exact output is luck.
    M_res = math.ceil(2 * math.pi * g)
    upto = min(int(4 * math.pi * g) + 10, 4 * N + 10)
    ok = scan(theta, N, t, upto)
    Ms = np.arange(2, upto + 1)
    below = ok[Ms < M_res]
    above = ok[Ms >= M_res]
    frac_below = float(below.mean()) if below.size else None
    frac_above = float(above.mean()) if above.size else None
    # M_min (registered definition) and the first M starting a run of 4
    # consecutive successes, both read off the single scan
    idx = np.flatnonzero(ok)
    M = int(Ms[idx[0]]) if idx.size else None
    pr = prob_exact(M, theta, N, t) if M else None
    Mst = None
    for i in idx:
        if i + 3 < ok.size and ok[i:i + 4].all():
            Mst = int(Ms[i])
            break
    rec = dict(label=label, p0=p0, h=h, t=t, a=a, theta=theta,
               M_min=M, M_stable=Mst, prob=pr,
               c=(M / g if M else None),
               c_stable=(Mst / g if Mst else None),
               M_over_N=(M / N if M else None),
               Mst_over_N=(Mst / N if Mst else None),
               M_over_sqrtN=(M / math.sqrt(N) if M else None),
               Mst_over_sqrtN=(Mst / math.sqrt(N) if Mst else None),
               sqrt_t_Nmt=g, M_res=M_res, M_res_over_N=M_res / N,
               frac_ok_below_floor=frac_below, frac_ok_above_floor=frac_above,
               scan_upto=upto)
    print(f"{label:16s} h={h:5d} t={t:4d} a={a:.5f} M_min={M}(st {Mst}) "
          f"c={rec['c']:.3f} c_st={rec['c_stable']:.3f} M/N={rec['M_over_N']:.3f} "
          f"| floor M_res={M_res} M_res/N={M_res/N:.3f} "
          f"ok below {frac_below:.3f} above {frac_above:.3f}", flush=True)
    return rec


def first_prime_at_or_after(n):
    while not isprime(n):
        n += 1
    return n


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "main"
    recs = []
    if which == "main":
        # main batch: p ~ 1e8 and p ~ 1e12, three windows each, h in {1024,2048,4096}
        for base, bl in ((10**8, "1e8"), (10**12, "1e12")):
            for k, h in enumerate((1024, 2048, 4096)):
                p0 = first_prime_at_or_after(base + k * 100000)
                recs.append(run(p0, h, f"{bl}/w{k}"))
        # random-Y control near 1e12 (not of the form 10^k)
        for k, off in enumerate((274177813, 618033988, 931322574)):
            p0 = first_prime_at_or_after(10**12 + off)
            recs.append(run(p0, 2048, f"rand1e12/w{k}"))
        out = "ae_main.json"
    elif which == "heldout":
        for k in range(3):
            p0 = first_prime_at_or_after(10**15 + k * 100000)
            recs.append(run(p0, 2048, f"1e15/w{k}"))
        out = "ae_heldout.json"
    cs = [r["c"] for r in recs if r["c"]]
    print(f"\nc: min {min(cs):.4f}  max {max(cs):.4f}  mean {sum(cs)/len(cs):.4f}  "
          f"spread {max(cs)/min(cs):.3f}   (4 pi = {4*math.pi:.4f})")
    json.dump(recs, open(out, "w"), indent=1)
    print("wrote", out)
