"""Mechanism: exact difference Y d/(x(x+d)), and the mediant k+k' hypothesis."""
import numpy as np, math, sys, json
sys.path.insert(0, '.')
from pl import perx

def mech(Y, dstar, M=2000):
    d = perx(Y)
    x = d['x']; u = d['u']; pid = d['pid']
    mask = d['narrow'][pid]
    lo, hi = x.min(), x.max()
    inN = np.zeros(hi - lo + 1, dtype=bool); inN[x[mask] - lo] = True
    uu = np.full(hi - lo + 1, np.nan); uu[x - lo] = u
    kk = np.full(hi - lo + 1, -1, dtype=np.int64); kk[x - lo] = d['k'][pid]
    xs = x[mask]; xp = xs + dstar
    ok = (xp <= hi) & inN[np.clip(xp - lo, 0, hi - lo)]
    xs, xp = xs[ok], xp[ok]
    t = uu[xp - lo] - uu[xs - lo]; t -= np.round(t)
    close = np.abs(t) < 1.0 / M
    xc = xs[close]
    # exact first-order difference  Y*d/(x(x+d))
    Dex = Y * dstar / (xc.astype(float) * (xc.astype(float) + dstar))
    Dex -= np.round(Dex)
    Dall = Y * dstar / (xs.astype(float) * (xs.astype(float) + dstar)); Dall -= np.round(Dall)
    k1 = kk[xc - lo]
    # consecutive narrow passages in x: mediant denominator k + k_next
    order = np.argsort(d['xc'])
    nk = d['k'][order][d['narrow'][order]]
    med = nk[:-1] + nk[1:]
    hist = np.bincount(med)
    # is d* - k in the narrow k range, for close pairs?
    kmin_nar = int(nk.min()); kmax_nar = int(nk.max())
    rem = dstar - k1
    in_rng = (rem >= kmin_nar) & (rem <= kmax_nar)
    return dict(Y=Y, dstar=dstar, nclose=int(close.sum()),
        med_absD_close=float(np.median(np.abs(Dex))),
        med_absD_all=float(np.median(np.abs(Dall))),
        frac_D_small_close=float((np.abs(Dex) < 1.0/M).mean()),
        frac_D_small_all=float((np.abs(Dall) < 1.0/M).mean()),
        k_narrow_range=[kmin_nar, kmax_nar], W=int(d['W']),
        mediant_mean=float(med.mean()), mediant_median=float(np.median(med)),
        mediant_mode=int(np.argmax(hist)),
        mediant_top=[[int(i), int(hist[i])] for i in np.argsort(-hist)[:8]],
        frac_dstar_minus_k_in_range=float(in_rng.mean()),
        mean_k_close=float(k1.mean()), mean_k_all=float(kk[xs-lo].mean()),
        median_k_close=float(np.median(k1)), median_k_all=float(np.median(kk[xs-lo])))

if __name__ == '__main__':
    out = {}
    for Y, ds in [(10**8, 31), (10**9, 49)]:
        r = mech(Y, ds); out[str(Y)] = r
        print(f"--- Y={Y} d*={ds} ({r['nclose']} close) ---")
        print(f"  |Y d/(x(x+d))| mod 1: close median {r['med_absD_close']:.6f} vs all {r['med_absD_all']:.6f}")
        print(f"     frac < 1/M: close {r['frac_D_small_close']:.3f}  all {r['frac_D_small_all']:.4f}")
        print(f"  narrow k range {r['k_narrow_range']} (W={r['W']});  mean k close {r['mean_k_close']:.2f} vs all {r['mean_k_all']:.2f}")
        print(f"  mediant k+k_next: mean {r['mediant_mean']:.2f} median {r['mediant_median']:.1f} mode {r['mediant_mode']}  top {r['mediant_top'][:5]}")
        print(f"  d*-k in narrow range for {r['frac_dstar_minus_k_in_range']:.3f} of close pairs")
    json.dump(out, open('mech.json','w'), indent=1)
