"""P1 (M-independence), P5 (prime structure), P6 (clo co-location), P7 (ratios)."""
import numpy as np, math, sys, json
sys.path.insert(0, '.')
from pl import perx, narrow_set
from od import DM, cd_profile

def clo_profile(x, u, M, dmax):
    N = len(x); lo, hi = x.min(), x.max()
    pos = np.full(hi - lo + 1, -1, dtype=np.int64); pos[x - lo] = np.arange(N)
    cl = np.zeros(dmax + 1); np_ = np.zeros(dmax + 1, dtype=np.int64)
    for d in range(1, dmax + 1):
        xp = x + d; ok = xp <= hi
        idx = np.full(N, -1, dtype=np.int64); idx[ok] = pos[xp[ok] - lo]
        sel = idx >= 0
        if not sel.any(): continue
        t = u[idx[sel]] - u[sel]; t = t - np.round(t)
        cl[d] = float((np.abs(t) < 1.0 / M).mean()); np_[d] = int(sel.sum())
    return cl, np_

def isprime(n):
    if n < 2: return False
    for p in range(2, int(n**0.5) + 1):
        if n % p == 0: return False
    return True

def run(Y, Ms=(500, 1000, 2000, 4000), dmax=None):
    d = perx(Y)
    x, u, pid, kk = narrow_set(d)
    N = len(x); P = int(d['narrow'].sum()); ell = N / P; W = int(d['W'])
    if dmax is None: dmax = int(4 * ell) + 10
    out = dict(Y=Y, N=N, P=P, ell=ell, W=W, Y16=Y**(1/6), dmax=dmax, byM={})
    for M in Ms:
        c, npair = cd_profile(x, u, M, dmax)
        ds = int(np.argmax(c[1:]) + 1)
        out['byM'][str(M)] = dict(dstar=ds, c_dstar=float(c[ds]),
                                  OD=float(c.sum()),
                                  top8=[int(i) for i in np.argsort(-c[1:])[:8] + 1])
        if M == 2000:
            cl, _ = clo_profile(x, u, M, dmax)
            dc = int(np.argmax(cl[1:]) + 1)
            lo_, hi_ = max(1, round(0.5*ds)), round(1.5*ds)
            win = list(range(lo_, hi_ + 1))
            pr = [c[i] for i in win if isprime(i)]
            co = [c[i] for i in win if not isprime(i)]
            out['M2000'] = dict(dstar=ds, clo_argmax=dc, clo_max=float(cl[dc]),
                                clo_med=float(np.median(cl[1:])), base=2.0/M,
                                spike=float(cl[dc]/(2.0/M)),
                                gap=abs(dc-ds), nprime=len(pr), ncomp=len(co),
                                rho_p=float(np.mean(pr)/np.mean(co)) if co and pr else None,
                                d_over_ell=ds/ell, d_over_W=ds/W, d_over_Y16=ds/Y**(1/6),
                                clo=cl.tolist(), c=c.tolist())
    return out

if __name__ == '__main__':
    res = {}
    for Y in [int(a) for a in sys.argv[1:]]:
        r = run(Y); res[str(Y)] = r
        m = r['M2000']
        print(f"Y={Y:>14} N={r['N']:>7} P={r['P']:>5} l={r['ell']:7.2f} W={r['W']:>4} "
              f"Y^1/6={r['Y16']:8.2f}")
        print(f"   d* by M: " + "  ".join(f"M={k}:{v['dstar']}" for k, v in r['byM'].items()))
        print(f"   M=2000: d*={m['dstar']} clo_argmax={m['clo_argmax']} gap={m['gap']} "
              f"spike={m['spike']:.2f}x  rho_p={m['rho_p']}")
        print(f"   d*/l={m['d_over_ell']:.3f} d*/W={m['d_over_W']:.3f} d*/Y^(1/6)={m['d_over_Y16']:.3f}")
        print(f"   top8(M=2000)={r['byM']['2000']['top8']}")
    json.dump(res, open('scan.json', 'w'))
