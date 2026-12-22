"""Round 197, Hardy-Littlewood side: rho(t) - 1 for class points Q t apart (twins: four-point sums {0,2,Qt,Qt+2}
over S({0,2})^2 as in r42.rho_twin; primes: two-point S({0,Qt}) with the factors p | Q removed), streamed over
t = 1..tmax in chunks, with the prefix sums F1(t) = sum_{u<=t} f(u), F2(t) = sum_{u<=t} F1(u) recorded at a list of
breakpoints. Any sum of f against a piecewise-linear weight (trapezoid of pair counts between two windows, triangle
within one window) is then a combination of F1, F2 at the breakpoints. usage: imported by r197_analyse.py"""
import os, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCR = '/home/bas/.claude/jobs/984f6317/tmp/r197'


def small_primes(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


PR = small_primes(300_000)
PR2 = small_primes(20_000_000)          # for the constants: the mean of rho - 1 must vanish to far better than 1e-8
C2 = 0.6601618158468695739278121100145557784326233602847334133194484233354056423  # twin-prime constant


def log_const(fn_log, c, qf, P0=20_000_000):
    """sum_{p > max qf} fn_log(p) over all primes: primes to P0 plus the tail of its leading term c/p^2 (c given
    analytically; a numerical c from fn_log at large p is below float64 resolution and gave a bias of 6.5e-7),
    sum_{p > P0} 1/p^2 ~ 1/(P0 ln P0) (prime number theorem; relative error of the tail about 1/ln P0)."""
    P = PR2[PR2 > max(qf)].astype(np.float64)
    head = float(np.sum(fn_log(P)))
    return head + c / (P0 * math.log(P0))


def _factor_mark(t1, n, p, start_residue, cof, L, add):
    """indices i in [0, n) with (t1 + i) = start_residue mod p: add 'add' to L, divide cof by p fully."""
    idx = np.arange((start_residue - t1) % p, n, p)
    if len(idx) == 0:
        return
    L[idx] += add
    for _ in range(60):
        m = cof[idx] % p == 0
        if not m.any():
            break
        cof[idx[m]] //= p
        idx = idx[m]


def f_twin(t1, t2, Q):
    """rho_twin(t) - 1 for t in [t1, t2), t >= 1: S({0,2,Qt,Qt+2})/S({0,2})^2 with p | Q removed (r42.rho_twin)."""
    qf = [int(p) for p in PR[PR < 50] if Q % p == 0]
    P = PR[PR > max(qf)]
    n = t2 - t1
    fn = lambda p: (1 - 4 / p) / (1 - 2 / p) ** 2
    pf = P.astype(np.float64)
    L = np.full(n, log_const(lambda p: np.log(fn(p)), -4.0, qf))   # ln fn(p) = ln(1 - 4/(p-2)^2) ~ -4/p^2
    # p | t  (the factor at p: 1/(1-2/p) instead of fn(p))
    cof = np.arange(t1, t2, dtype=np.int64)
    for p in qf:                                                         # the factors p | Q of t do not enter rho
        for _ in range(60):
            m = cof % p == 0
            if not m.any():
                break
            cof[m] //= p
    g1 = lambda p: np.log((1 / (1 - 2 / p)) / fn(p))
    for p in P[P <= math.isqrt(t2) + 1]:
        _factor_mark(t1, n, int(p), 0, cof, L, g1(int(p)))
    big = cof > 1
    L[big] += g1(cof[big].astype(np.float64))
    # p | Q t +- 2  (factor (1-3/p)/(1-2/p)^2 instead of fn(p)); the odd part of Q t +- 2 has no factor of Q
    lim = math.isqrt(Q * t2 + 2) + 1
    g2 = lambda p: np.log(((1 - 3 / p) / (1 - 2 / p) ** 2) / fn(p))
    for s in (-1, 1):
        cof = np.abs(Q * np.arange(t1, t2, dtype=np.int64) + 2 * s)
        for _ in range(64):
            m = (cof % 2 == 0) & (cof > 0)
            if not m.any():
                break
            cof[m] //= 2
        for p in P[P <= lim]:
            p = int(p)
            k0 = (-2 * s * pow(Q, -1, p)) % p
            _factor_mark(t1, n, p, k0, cof, L, g2(p))
        big = cof > 1
        L[big] += g2(cof[big].astype(np.float64))
    return np.exp(L) - 1


def f_prime(t1, t2, Q):
    """S({0, Q t})/(normalised) - 1 with p | Q removed: c_Q prod_{p | t, p not | Q} (p-1)/(p-2) - 1."""
    qf = [int(p) for p in PR[PR < 50] if Q % p == 0]
    P = PR[PR > max(qf)]
    n = t2 - t1
    pf = P.astype(np.float64)
    cq = C2 / math.prod(1 - 1 / (p - 1) ** 2 for p in qf if p > 2)      # c_Q = prod_{p > max qf} (1 - 1/(p-1)^2), exact via C2
    L = np.full(n, math.log(cq))
    cof = np.arange(t1, t2, dtype=np.int64)
    for p in qf:                                                         # strip the factors p | Q from t (no effect on rho)
        for _ in range(60):
            m = cof % p == 0
            if not m.any():
                break
            cof[m] //= p
    g = lambda p: np.log((p - 1) / (p - 2))
    for p in P[P <= math.isqrt(t2) + 1]:
        _factor_mark(t1, n, int(p), 0, cof, L, g(int(p)))
    big = cof > 1
    L[big] += g(cof[big].astype(np.float64))
    return np.exp(L) - 1


def stream(kind, Q, tmax, breakpoints, chunk=10 ** 7, verbose=True):
    """F1, F2 at each breakpoint t (1 <= t <= tmax). Cached per (kind, Q) in SCR; recomputed if a breakpoint is new."""
    fn = os.path.join(SCR, 'hl_%s_%d.json' % (kind, Q))
    cache = json.load(open(fn)) if os.path.exists(fn) else {}
    need = sorted(set(int(t) for t in breakpoints) - set(int(k) for k in cache))
    if not need:
        return {int(k): tuple(v) for k, v in cache.items()}
    f = f_twin if kind == 'twin' else f_prime
    F1 = 0.0; F2 = 0.0; pos = 0
    import time
    for t1 in range(1, max(need) + 1, chunk):
        t2 = min(t1 + chunk, max(need) + 1)
        tt = time.time()
        v = f(t1, t2, Q)
        c1 = F1 + np.cumsum(v)                       # F1(t) for t in [t1, t2)
        c2 = F2 + np.cumsum(c1)
        while pos < len(need) and need[pos] < t2:
            t = need[pos]
            cache[str(t)] = (float(c1[t - t1]), float(c2[t - t1]))
            pos += 1
        F1 = float(c1[-1]); F2 = float(c2[-1])
        if verbose:
            print('   hl %s Q=%d chunk [%d, %d) %.0fs  mean f %.3e  F1 %.4f' % (kind, Q, t1, t2, time.time() - tt, v.mean(), F1), flush=True)
        json.dump(cache, open(fn, 'w'))
    return {int(k): tuple(v) for k, v in cache.items()}


def ramp_sum(F, a, b):
    """sum_{s=a+1}^{b} (s - a) f(s) from the prefix sums F = {t: (F1, F2)}; needs F at b, a, b-1, a-1 (a >= 1)."""
    F1b = F[b][0]; F2b1 = F[b - 1][1]; F2a1 = F[a - 1][1]
    return (b - a) * F1b - (F2b1 - F2a1)


def flat_sum(F, a, b):
    """sum_{s=a+1}^{b} f(s)."""
    return F[b][0] - F[a][0]


def trapezoid_breaks(t0, nA, nB):
    """pair-count weight between A (nA class points) and B (nB) whose first points are Q t0 apart:
    w(t) for lag t = t0 + s, s in [-(nA-1), nB-1], w = max(0, min(nA, nB - s) - max(0, -s)).
    Returns the breakpoints needed and a function computing sum_t w(t) f(t) from F."""
    n1, n2 = min(nA, nB), max(nA, nB)
    # s from -nA to nB: rises linearly from 0 at s=-nA to n1 at s=-nA+n1, flat to s=nB-n1, falls to 0 at s=nB
    pts = [t0 - nA, t0 - nA + n1, t0 + nB - n1, t0 + nB]
    breaks = []
    for p in pts:
        breaks += [p, p - 1]

    def value(F):
        tot = ramp_sum(F, pts[0], pts[1])                              # rising part: weight s - pts[0]
        tot += n1 * flat_sum(F, pts[1], pts[2])                        # flat
        # falling part: weight pts[3] - s for s in (pts[2], pts[3]]: = n1 * flat - ramp from pts[2]
        tot += (pts[3] - pts[2]) * flat_sum(F, pts[2], pts[3]) - ramp_sum(F, pts[2], pts[3])
        return tot
    return [b for b in breaks if b >= 1], value


def triangle_breaks(n):
    """within one window of n class points: sum_{s=1}^{n-1} (n - s) f(s) = n F1(n-1) - sum s f(s)."""
    breaks = [n - 1, n - 2, 0]

    def value(F):
        return n * F[n - 1][0] - ramp_sum(F, 0, n - 1)
    return [b for b in breaks if b >= 1], value


if __name__ == '__main__':
    # self-test: f_twin against r42.rho_twin, and the prefix-sum sums against direct sums with a random f
    import sys
    sys.path.insert(0, HERE)
    import r42
    for Q in (210, 2310):
        n = 20000
        a = r42.rho_twin(n, Q)[1:]
        b = f_twin(1, n, Q) + 1
        c = np.concatenate([f_twin(1, 7000, Q), f_twin(7000, n, Q)]) + 1
        print('Q=%d max|f_twin - r42.rho_twin| = %.2e  chunked %.2e' % (Q, np.abs(a - b).max(), np.abs(a - c).max()))
    rng = np.random.default_rng(1)
    f = rng.normal(size=5001); f[0] = 0
    F1 = np.cumsum(f); F2 = np.cumsum(F1)
    F = {t: (F1[t], F2[t]) for t in range(5001)}; F[0] = (0.0, 0.0); F[-1] = (0.0, 0.0)
    t0, nA, nB = 1200, 300, 500
    br, val = trapezoid_breaks(t0, nA, nB)
    direct = sum(max(0, min(nA, nB - s) - max(0, -s)) * f[t0 + s] for s in range(-nA, nB + 1))
    print('trapezoid: prefix %.10f direct %.10f' % (val(F), direct))
    br, val = triangle_breaks(400)
    direct = sum((400 - s) * f[s] for s in range(1, 400))
    print('triangle: prefix %.10f direct %.10f' % (val(F), direct))
    direct = sum(max(0, min(nB, nA - s) - max(0, -s)) * f[t0 + s] for s in range(-nB, nA + 1))
    br, val = trapezoid_breaks(t0, nB, nA)
    print('trapezoid (nA > nB): prefix %.10f direct %.10f' % (val(F), direct))
    import time
    t = time.time(); v = f_twin(10 ** 7, 2 * 10 ** 7, 210); print('f_twin chunk 1e7: %.0fs mean %.4e (expect O(1e-7))' % (time.time() - t, v.mean()))
    t = time.time(); v = f_prime(10 ** 7, 2 * 10 ** 7, 210); print('f_prime chunk 1e7: %.0fs mean %.4e' % (time.time() - t, v.mean()))
    v = f_prime(1, 10 ** 6, 210); print('f_prime sum_{t<1e6} (rho-1) = %.4f (expect about -(1/2) ln t + c)' % v.sum())
    v = f_twin(1, 10 ** 6, 210); print('f_twin sum_{t<1e6} (rho-1) = %.4f' % v.sum())
    print('twin constant prod_{p>7} fn(p):', math.exp(log_const(lambda p: np.log((1 - 4 / p) / (1 - 2 / p) ** 2), -4.0, [2, 3, 5, 7])))
