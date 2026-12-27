"""Does the SAME law, with run-local beta instead of the band average, explain Var(B)?
Within a run beta is nearly constant, so Var(B_p) = sigma^2 sum_{|h|<L}(L-|h|) 6B2({h beta_p}),
the classical discrepancy sum for a rotation - small for typical beta. That is section 337's
super-cancellation."""
import sys, math, numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h294")
from runlib import block

def B2f(u):
    f = u - np.floor(u)
    return 6*f*f - 6*f + 1

rng = np.random.default_rng(294)
for exp in (9, 10):
    base = 10**exp
    Ys = [int(base + rng.integers(1, base//8)) for _ in range(6)]
    row = []
    for Y in Ys:
        d = block(Y); nar = d['narrow']
        s2 = 1.0/12.0
        L = d['L'][nar]; B = d['B'][nar]
        bmid = d['beta'][((d['st'][nar] + d['en'][nar])//2)]
        vloc = np.empty(len(L)); vband = np.empty(len(L))
        # band-average r(h) for the same lags
        be = d['beta']
        for a in range(len(L)):
            l = int(L[a]); h = np.arange(1, l)
            w = (l - h)
            vloc[a]  = s2*(l + 2.0*float((w*B2f(h*bmid[a])).sum()))
            vband[a] = s2*(l + 2.0*float((w*np.array([B2f(hh*be).mean() for hh in h])).sum())) if l <= 60 else np.nan
        row.append((float(np.mean(B*B)), float(np.mean(vloc)),
                    float(np.nanmean(vband[~np.isnan(vband)])) if np.any(~np.isnan(vband)) else np.nan,
                    float(np.median(L))))
    m = np.array(row)
    print("exp=%d  mean B^2 measured %.4f | predicted from run-local beta %.4f (ratio %.3f) "
          "| from band-averaged r(h) %.4f (ratio %.3f) | median L %.0f"
          % (exp, m[:,0].mean(), m[:,1].mean(), m[:,1].mean()/m[:,0].mean(),
             m[:,2].mean(), m[:,2].mean()/m[:,0].mean(), m[:,3].mean()))
