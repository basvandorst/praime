import sys, os, json, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from passlib import block_passages, per_k, cf_maxpq

SEED = 48244
Yc = 10**10
rnd = random.Random(SEED)
Ys = [rnd.randrange(Yc, int(1.2*Yc)) for _ in range(24)]
rows = []
allk = []
for Y in Ys + [Yc]:
    d = block_passages(Y, 1.0)
    nar = d['narrow']; B = d['B'][nar]
    net = float(B.sum()); sab = float(np.abs(B).sum())
    ks, xi, ab, npk = per_k(d)
    rows.append(dict(Y=Y, is10k=(Y == Yc), npass=int(nar.sum()),
                     net=net, sumabs=sab, R=abs(net)/sab,
                     depth=sab/max(abs(net), 1e-9),
                     sumabs_over_Y13=sab/Y**(1/3), mu=d['mu'],
                     nk=len(ks), rms=float(np.sqrt((B**2).mean()))))
    if Y != Yc:
        s = math.sqrt(1.0)
        for i, k in enumerate(ks):
            v = math.sqrt(Y/k)
            allk.append(dict(Y=Y, k=int(k), xi=float(xi[i]), ab=float(ab[i]), npk=int(npk[i]),
                             s1=v*2 - math.floor(v*2), s2=int(k) % 2, s3=int(k) % 3,
                             s4=cf_maxpq(v), s5=abs(v - round(v)),
                             s6=sum(1 for t in range(1, int(k)+1) if math.gcd(t, int(k)) == 1)/k))
R = np.array([r['R'] for r in rows if not r['is10k']])
S = np.array([r['sumabs_over_Y13'] for r in rows if not r['is10k']])
D = np.array([r['depth'] for r in rows if not r['is10k']])
summ = dict(nY=len(R), R_median=float(np.median(R)), R_min=float(R.min()), R_max=float(R.max()),
            R_sd=float(R.std(ddof=1)), R_SE_median=float(1.2533*R.std(ddof=1)/math.sqrt(len(R))),
            maxmin=float(R.max()/R.min()),
            sumabs_relsd=float(S.std(ddof=1)/S.mean()), sumabs_mean=float(S.mean()),
            depth_median=float(np.median(D)), depth_q1=float(np.percentile(D,25)), depth_q3=float(np.percentile(D,75)),
            R_at_10k=float([r['R'] for r in rows if r['is10k']][0]),
            sumabs_over_Y13_at_10k=float([r['sumabs_over_Y13'] for r in rows if r['is10k']][0]),
            n_kpairs=len(allk))
json.dump(dict(seed=SEED, Yc=Yc, summary=summ, rows=rows, kdata=allk), open('run_a.json','w'))
print(json.dumps(summ, indent=1))
