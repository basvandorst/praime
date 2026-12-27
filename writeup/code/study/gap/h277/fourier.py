"""Route 1: Fourier / Gauss-sum completion of Delta. Exact Delta, bounded-error partial sums."""
import math, numpy as np

def c_terms(h, D, W):
    """Sw(h) = sum_{s=1}^W sin(2 pi h s/D), closed form. Returns float64 array."""
    a = np.pi * h / D
    return np.sin(a * W) * np.sin(a * (W + 1)) / np.sin(a)

def T_array(r, D, hs):
    """T(h) = sum_{t} e(h r_t/D) for h in hs. Exact int64 modular reduction when it fits."""
    acc_re = np.zeros(len(hs)); acc_im = np.zeros(len(hs))
    safe = D * int(hs[-1]) < 2**62
    for rt in r:
        if safe:
            ph = ((hs.astype(np.int64) * np.int64(rt)) % D) / D
        else:
            ph = np.mod(hs.astype(np.float64) * (rt / D), 1.0)
        acc_re += np.cos(2 * np.pi * ph); acc_im += np.sin(2 * np.pi * ph)
    return acc_re, acc_im, safe

def partial(r, l, D, W, Hcap, chunk=4000):
    """cumulative Delta_H for H=1..Hcap.  Delta_H = -l/D + (2/D) sum_h [-2 Sw Im T - Re T]."""
    out = np.empty(Hcap, dtype=np.float64)
    pos = 0; safe_all = True
    for lo in range(1, Hcap + 1, chunk):
        hi = min(lo + chunk - 1, Hcap)
        hs = np.arange(lo, hi + 1)
        Sw = c_terms(hs, D, W)
        re, im, safe = T_array(r, D, hs)
        safe_all &= safe
        out[pos:pos + len(hs)] = (2.0 / D) * (-2.0 * Sw * im - re)
        pos += len(hs)
    return -l / D + np.cumsum(out), safe_all

def stable_H(cum, delta, Hcap):
    """least H such that |Delta_H' - delta| < 1/2 for every H' in [H, Hcap]."""
    bad = np.nonzero(np.abs(cum - delta) >= 0.5)[0]
    if len(bad) == 0: return 1
    last = int(bad[-1]) + 1          # 1-indexed h
    return last + 1 if last < Hcap else None

def toy_test():
    """Exact Fourier inversion on a toy modulus: validates c_h algebra independent of the object."""
    bad = 0; n = 0
    for D, W, l in ((97, 10, 7), (101, 3, 5), (233, 40, 9), (64, 7, 6)):
        rng = np.random.default_rng(5)
        r = [int(v) for v in rng.integers(0, D, l)]
        dm = sum(1 for v in r if v <= W); dp = sum(1 for v in r if v >= D - W)
        delta = dp - dm
        cum, _ = partial(r, l, D, W, (D - 1) // 2, chunk=64)
        n += 1
        if abs(cum[-1] - delta) > 1e-9: bad += 1; print("  toy FAIL", D, W, cum[-1], delta)
    print("toy exact-inversion test:", bad, "failures of", n)
    return bad

if __name__ == "__main__":
    toy_test()
