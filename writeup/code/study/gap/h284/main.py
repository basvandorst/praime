"""P2-P5: where does T = |sum_k Xi_k| sit between S2 (sqrt-cancellation in k) and S1 (trivial)?"""
import sys, os, json, math, random
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'h280'))
from passlib import block_passages, per_k

SEED = 7281995
NSH = 400

def one(Y, rng):
    d = block_passages(Y, 1.0)
    ks, xi, ab, npk = per_k(d)
    T = abs(xi.sum()); S2 = math.sqrt((xi**2).sum()); S1 = np.abs(xi).sum()
    # P5 control: random signs on |Xi_k| (preserves the k-marginal exactly)
    a = np.abs(xi)
    sh = np.array([abs((a * rng.choice([-1.0, 1.0], size=a.size)).sum()) / S2
                   for _ in range(NSH)])
    return dict(Y=int(Y), nk=int(len(ks)), K0max=int(ks.max()),
                T=float(T), S2=float(S2), S1=float(S1),
                r2=float(T/S2), r1=float(T/S1),
                sh_med=float(np.median(sh)), sh_lo=float(np.quantile(sh,0.05)),
                sh_hi=float(np.quantile(sh,0.95)),
                npass=int(d['npass']), narrow=int(d['narrow'].sum()))

def run(Yc, n, tag, rng, pyrng):
    rows = []
    for _ in range(n):
        Y = pyrng.randrange(Yc, int(1.2*Yc))
        rows.append(one(Y, rng))
    r2 = np.array([r['r2'] for r in rows]); r1 = np.array([r['r1'] for r in rows])
    S2 = np.array([r['S2'] for r in rows]); S1 = np.array([r['S1'] for r in rows])
    Ys = np.array([r['Y'] for r in rows], dtype=float)
    summ = dict(tag=tag, n=n,
        r2_med=float(np.median(r2)), r2_max=float(r2.max()), r2_over3=int((r2>3).sum()),
        r1_med=float(np.median(r1)), r1_max=float(r1.max()),
        S2_over_Y14=float(np.median(S2/Ys**0.25)), S1_over_Y13=float(np.median(S1/Ys**(1/3))),
        nk_med=float(np.median([r['nk'] for r in rows])),
        sh_med_med=float(np.median([r['sh_med'] for r in rows])))
    print(tag, json.dumps(summ))
    return rows, summ

pyrng = random.Random(SEED); rng = np.random.default_rng(SEED)
out = {}
for Yc, n, tag in ((10**9, 12, 'e9'), (10**10, 24, 'e10')):
    rows, summ = run(Yc, n, tag, rng, pyrng)
    out[tag] = dict(rows=rows, summary=summ)
# labelled control point: Y = 10^10 exactly
out['Y10k'] = one(10**10, rng)
print('Y=10^10 exactly:', json.dumps({k: out['Y10k'][k] for k in ('r2','r1','nk','T','S2','S1')}))
json.dump(out, open('main.json','w'), indent=1)
