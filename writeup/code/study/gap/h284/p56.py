"""P5 in its registered form + P6 injection calibration."""
import json, math, numpy as np
V = json.load(open('vecs.json'))
rng = np.random.default_rng(20261227)
res = {}
for tag in V:
    xis = [np.array(r['xi']) for r in V[tag]]
    true_r2 = np.array([abs(x.sum())/math.sqrt((x**2).sum()) for x in xis])
    tm = float(np.median(true_r2))
    # registered P5: distribution of the median-over-Y of shuffled r2 (signs flipped, |Xi| kept)
    meds = []
    for _ in range(400):
        rr = [abs((np.abs(x)*rng.choice([-1.0,1.0],size=x.size)).sum())/math.sqrt((x**2).sum())
              for x in xis]
        meds.append(np.median(rr))
    meds = np.array(meds)
    pct = float((meds < tm).mean()*100)
    lo, hi = float(np.quantile(meds,0.05)), float(np.quantile(meds,0.95))
    # P6 injection: bias signs toward +1 with probability p, measure z of the median shift
    inj = {}
    for p in (0.05,0.10,0.15,0.20,0.30):
        m2 = []
        for _ in range(200):
            rr = []
            for x in xis:
                a = np.abs(x)
                s = rng.choice([-1.0,1.0],size=a.size)
                flip = rng.random(a.size) < p
                s[flip] = 1.0
                rr.append(abs((a*s).sum())/math.sqrt((x**2).sum()))
            m2.append(np.median(rr))
        m2 = np.array(m2)
        z = (m2.mean()-meds.mean())/meds.std(ddof=1)
        inj[p] = dict(med=float(m2.mean()), z=float(z))
    res[tag] = dict(n=len(xis), true_med=tm, sh_med=float(np.median(meds)),
                    sh_lo=lo, sh_hi=hi, percentile=pct,
                    inside=bool(lo <= tm <= hi), injection=inj)
    print(tag, json.dumps(res[tag], indent=1))
json.dump(res, open('p56.json','w'), indent=1)
