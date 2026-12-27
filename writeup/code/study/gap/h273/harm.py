"""h273: one harmonic curve per piece, three statistics derived from it.

M_first        = least M with |Psi_M - Psi| < 1/2
M_stable_6l    = least M with |Psi_M' - Psi| < 1/2 for all M' in [M, 6*ell]   (sec 312 / h268)
M_stable_20000 = least M with |Psi_M' - Psi| < 1/2 for all M' in [M, 20000]   (sec 286 / h243)
Exact integers for r_t, D, the exception tests and the Psi rational; float64 only for the sums.
Usage: harm.py <mode> <Y> <out.json> [stride]
"""
import sys, json, math
from fractions import Fraction
import numpy as np

CAP286 = 20000

def icbrt(n):
    r = int(round(n ** (1/3)))
    while r**3 > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r

def isqrt(n):
    r = int(n**0.5)
    while r*r > n: r -= 1
    while (r+1)**2 <= n: r += 1
    return r

def piece(Y, x0):
    ell = icbrt(x0**4 // Y)
    if ell < 2: ell = 2
    D = x0**3
    Ym = Y % D
    r = [(Ym * (x0*x0 - x0*t + t*t)) % D for t in range(ell)]
    return ell, D, r

def curve(u, Mcap, blk=256):
    """Psi_M for M = 1..Mcap, Psi_M = -sum_{m<=M} (1/(pi m)) sum_t sin(2 pi m u_t)"""
    c = np.empty(Mcap + 1); c[0] = 0.0
    tw = 2.0 * np.pi * u
    for lo in range(1, Mcap + 1, blk):
        hi = min(lo + blk, Mcap + 1)
        ms = np.arange(lo, hi, dtype=np.float64)[:, None]
        c[lo:hi] = np.sin(ms * tw[None, :]).sum(axis=1)
    m = np.arange(1, Mcap + 1, dtype=np.float64)
    return -np.cumsum(c[1:] / (np.pi * m))

def least_stable(err, cap):
    """least M such that err[M'-1] < 0.5 for every M' in [M, cap]; -1 if none"""
    seg = err[:cap]
    bad = np.nonzero(seg >= 0.5)[0]
    if len(bad) == 0: return 1
    lb = int(bad[-1])
    return lb + 2 if lb + 2 <= cap else -1

def measure(Y, x0):
    ell, D, r = piece(Y, x0)
    Psi = float(Fraction(sum(r), D) - Fraction(ell, 2))
    u = np.array(r, dtype=np.float64) / float(D)
    Mcap = max(CAP286, 6 * ell)
    err = np.abs(curve(u, Mcap) - Psi)
    ok = err < 0.5
    first = int(np.argmax(ok)) + 1 if ok.any() else -1
    return dict(x0=x0, ell=ell, M_first=first,
                M_st_6l=least_stable(err, 6 * ell),
                M_st_20000=least_stable(err, CAP286),
                n_int=sum(1 for ri in r if ri == 0),
                min_norm=min(min(ri, D - ri) for ri in r) / float(D),
                x0_div=int(Y % x0 == 0))

def tiling_x0(Y, stride=1):
    A = isqrt(Y); out = []; x0 = max(2, icbrt(Y) // 8)
    # start where ell >= 2, i.e. x0^4/Y >= 8
    x0 = max(2, int((8 * Y) ** 0.25))
    while x0 <= A:
        out.append(x0)
        ell = icbrt(x0**4 // Y)
        x0 += max(2, ell)
    if stride > 1:
        divs = [x for x in out if Y % x == 0]
        out = out[::stride] + [d for d in divs if d not in out[::stride]]
        out.sort()
    return out

def sample_x0(Y, lo, hi, n, seed):
    rng = np.random.default_rng(seed)
    xs = np.unique(np.round(np.exp(rng.uniform(math.log(lo), math.log(hi), n))).astype(np.int64))
    return [int(x) for x in xs]

if __name__ == "__main__":
    mode, Y, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    stride = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    if mode == "tile":
        xs = tiling_x0(Y, stride)
    else:
        W286 = {10**8: (2600, 10000), 10**10: (2600, 76000), 10**12: (12000, 240000)}
        lo, hi = W286.get(Y, (2600, int(0.76 * isqrt(Y))))   # sec 286's own windows
        xs = sample_x0(Y, lo, hi, 30, 20261227 + (Y % 1000))
    rows = []
    for x0 in xs:
        r = measure(Y, x0); rows.append(r)
        print(f"x0={x0:>7} ell={r['ell']:>5} first={r['M_first']:>6} "
              f"st6={r['M_st_6l']:>6} st20k={r['M_st_20000']:>6} "
              f"nint={r['n_int']} div={r['x0_div']}", flush=True)
    json.dump({"Y": Y, "mode": mode, "stride": stride, "rows": rows}, open(out, "w"))
    print("wrote", out, len(rows), "pieces")
