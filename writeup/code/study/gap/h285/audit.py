"""h285: pointwise vs average-over-Y audit. Exact integer counts; floats only for reporting."""
import json, math, random, sys
import numpy as np

def nd_profile(Y, Mmax):
    """Return (zero, sorted ratios x/t) so |ND(Y,M)| = zero + #{ratio > M}. Exact ints for t."""
    A = math.isqrt(Y)
    x = np.arange(1, A + 1, dtype=np.int64)
    r = Y % x
    t = np.minimum(r, x - r)
    zero = int(np.count_nonzero(t == 0))
    pos = t > 0
    ratio = x[pos].astype(np.float64) / t[pos]
    ratio.sort()
    return A, zero, ratio

def nd_count(zero, ratio, M):
    return zero + int(len(ratio) - np.searchsorted(ratio, float(M), side='right'))

def per_Y(Y):
    Mstar = int(round(math.sqrt(2) * Y ** 0.25))
    A, zero, ratio = nd_profile(Y, 3 * Mstar)
    nd_star = nd_count(zero, ratio, Mstar)
    rho = nd_star / (2 * A / Mstar)
    Ms = np.arange(1, 3 * Mstar + 1, dtype=np.float64)
    cnt = zero + (len(ratio) - np.searchsorted(ratio, Ms, side='right'))
    cost = Ms + cnt
    i = int(np.argmin(cost))
    ref = 2 * math.sqrt(2) * Y ** 0.25
    return rho, float(cost[i] / ref), int(Ms[i]), nd_star, A, Mstar

def run_scale(Y0, nY, seed, tag):
    rnd = random.Random(seed)
    rows = []
    for _ in range(nY):
        Y = rnd.randrange(Y0, 2 * Y0)
        rho, c, Margmin, nd_star, A, Mstar = per_Y(Y)
        rows.append(dict(Y=Y, rho=rho, c=c, Margmin=Margmin, nd=nd_star, A=A, Mstar=Mstar))
    rho = np.array([r['rho'] for r in rows]); c = np.array([r['c'] for r in rows])
    out = dict(tag=tag, Y0=Y0, nY=nY, seed=seed,
               rho_median=float(np.median(rho)), rho_mean=float(rho.mean()),
               rho_cv=float(rho.std(ddof=1) / rho.mean()),
               rho_min=float(rho.min()), rho_max=float(rho.max()),
               c_median=float(np.median(c)), c_mean=float(c.mean()),
               c_min=float(c.min()), c_max=float(c.max()),
               frac_c_below1=float((c < 1).mean()), rows=rows)
    return out

def pieces(Y, npc, seed):
    """Per-piece near-integer counts at the error-1 cut, exact integers."""
    rnd = random.Random(seed)
    A = math.isqrt(Y); out = []
    tried = 0
    while len(out) < npc and tried < 20 * npc:
        tried += 1
        x0 = rnd.randrange(A // 2, A)
        D = x0 ** 3
        l = int(round((x0 ** 4 / Y) ** (1 / 3)))
        if l < 12: continue
        Ml = max(2, int(round(2 * math.sqrt(l))))
        thr = D / Ml
        n_exc = 0
        for t in range(l):
            r = (Y * (x0 * x0 - x0 * t + t * t)) % D
            if min(r, D - r) < thr: n_exc += 1
        out.append(dict(x0=x0, l=l, Ml=Ml, n_exc=n_exc, rho_pc=n_exc / (2 * l / Ml)))
    v = np.array([o['rho_pc'] for o in out])
    return dict(Y=Y, npc=len(out), rho_pc_median=float(np.median(v)),
                rho_pc_mean=float(v.mean()), rho_pc_cv=float(v.std(ddof=1) / v.mean()),
                rho_pc_min=float(v.min()), rho_pc_max=float(v.max()), rows=out)

if __name__ == '__main__':
    what = sys.argv[1]
    res = {}
    if what == 'main':
        res['s8'] = run_scale(10**8, 60, 20261227285, '1e8')
        res['s10'] = run_scale(10**10, 60, 20261227285 + 1, '1e10')
        res['pc8'] = pieces(10**8 + 7777777, 40, 20261227285 + 2)
        # C5: lower tail at 1e8 over 150 Y (rho only, cheap)
        rnd = random.Random(20261227285 + 3); tail = []
        for _ in range(150):
            Y = rnd.randrange(10**8, 2 * 10**8)
            tail.append(per_Y(Y)[0])
        res['tail8'] = dict(n=150, min=float(min(tail)), median=float(np.median(tail)),
                            cv=float(np.std(tail, ddof=1) / np.mean(tail)))
        json.dump(res, open('/tmp/claude-1000/s/132649991495/scratchpad/h285/main.json', 'w'), indent=1)
    elif what == 'heldout':
        res['s12'] = run_scale(10**12, 24, 20261227285 + 10, '1e12-heldout')
        json.dump(res, open('/tmp/claude-1000/s/132649991495/scratchpad/h285/heldout.json', 'w'), indent=1)
    for k, v in res.items():
        print(k, {kk: vv for kk, vv in v.items() if kk != 'rows'})
