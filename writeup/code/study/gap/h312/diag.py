"""Who are the near-coincidences at d = d*?  Their k, beta, and ||d beta||."""
import numpy as np, math, sys, json
sys.path.insert(0, '.')
from pl import perx

def diag(Y, dstar, M=2000):
    d = perx(Y)
    mask = d['narrow'][d['pid']]
    x = d['x']; u = d['u']; pid = d['pid']
    kall = d['k'][pid]; jall = d['j'][pid]; nall = d['n'][pid]
    lo, hi = x.min(), x.max()
    inN = np.zeros(hi - lo + 1, dtype=bool); inN[x[mask] - lo] = True
    uu = np.full(hi - lo + 1, np.nan); uu[x - lo] = u
    kk = np.full(hi - lo + 1, -1, dtype=np.int64); kk[x - lo] = kall
    jj = np.full(hi - lo + 1, -1, dtype=np.int64); jj[x - lo] = jall
    pp = np.full(hi - lo + 1, -1, dtype=np.int64); pp[x - lo] = pid
    xs = x[mask]
    xp = xs + dstar
    ok = (xp <= hi) & inN[np.clip(xp - lo, 0, hi - lo)]
    xs, xp = xs[ok], xp[ok]
    t = uu[xp - lo] - uu[xs - lo]; t = t - np.round(t)
    close = np.abs(t) < 1.0 / M
    xc, xcp = xs[close], xp[close]
    k1, k2 = kk[xc - lo], kk[xcp - lo]
    beta = Y / xc.astype(np.float64) ** 2
    db = dstar * beta; db -= np.round(db)
    res = dict(Y=Y, dstar=dstar, npair=int(len(xs)), nclose=int(close.sum()),
        frac=float(close.mean()), base=2.0/M,
        same_passage=float((pp[xc-lo] == pp[xcp-lo]).mean()),
        k_divides_d=float(np.mean([dstar % int(a) == 0 for a in k1])) if len(k1) else None,
        k1_top=[[int(a), int(b)] for a, b in zip(*np.unique(k1, return_counts=True))][:40],
        median_abs_dbeta=float(np.median(np.abs(db))),
        frac_dbeta_small=float((np.abs(db) < 1.0/M).mean()),
        k1_eq_d=float((k1 == dstar).mean()), k2_eq_d=float((k2 == dstar).mean()),
        gcd_kd=[[int(a), int(b)] for a, b in zip(*np.unique(
            np.array([math.gcd(int(a), dstar) for a in k1]), return_counts=True))],
        allk_top=[[int(a), int(b)] for a, b in zip(*np.unique(kall[mask], return_counts=True))][:40],
    )
    return res

if __name__ == '__main__':
    out = {}
    for Y, ds in [(10**8, 31), (10**9, 49)]:
        r = diag(Y, ds); out[str(Y)] = r
        print(f"--- Y={Y} d*={ds}: {r['nclose']} close of {r['npair']} pairs "
              f"({r['frac']:.5f} vs base {r['base']:.5f}) ---")
        print(f"  same passage: {r['same_passage']:.3f}   k|d*: {r['k_divides_d']:.3f}   "
              f"k1==d*: {r['k1_eq_d']:.3f}  k2==d*: {r['k2_eq_d']:.3f}")
        print(f"  median |d* beta|: {r['median_abs_dbeta']:.5f}  frac<1/M: {r['frac_dbeta_small']:.3f}")
        print(f"  gcd(k,d*) hist: {r['gcd_kd']}")
        print(f"  k of close pairs: {r['k1_top'][:18]}")
        print(f"  k of all narrow x: {r['allk_top'][:18]}")
    json.dump(out, open('diag.json','w'), indent=1)
