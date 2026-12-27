import json, math, sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, core, main as M_, tol as T_, wrap as W_
rnd = random.Random(317)
Yr = rnd.randrange(10**8, 10**10)
out = {}
for Y in (10**9, Yr):
    rows = M_.band(Y)
    rat = [max(v['h'] for v in r['sweepM'].values()) / min(v['h'] for v in r['sweepM'].values())
           for r in rows if len(r['sweepM']) >= 2]
    t = [r['tol']['0.5'] / r['tol']['2.0'] for r in rows if '0.5' in r['tol'] and '2.0' in r['tol']]
    hs = [r for r in rows if r['hmin_def']]
    fp = M_.analyse(Y, int(math.isqrt(Y)))
    ab = float(np.median([r['alpha'] for r in rows]))
    tt = T_.run(Y)
    ws = W_.study(Y, int(math.isqrt(Y) * 1.4))
    out[str(Y)] = dict(
        Y=Y, n=len(rows), l_med=float(np.median([r['l'] for r in rows])),
        H1_ratM=float(np.median(rat)) if rat else None,
        H2_ratTol=float(np.median(t)) if t else None,
        H3_alpha_ratio=(fp['alpha'] / ab) if fp else None,
        hmin_over_l=float(np.median([r['hmin_def'] / r['l'] for r in hs])),
        alpha=ab,
        eps_slope=float(np.median([r['slope'] for r in tt])) if tt else None,
        eps_slope_se=float(np.std([r['slope'] for r in tt], ddof=1) / math.sqrt(len(tt))) if len(tt) > 1 else None,
        nclass_over_l=ws['nclass_over_l'], runs_per_class=ws['runs_per_class'],
        poly_exceptions=ws['poly_exceptions'],
        nclass=ws['nclass'], pred=ws['pred_l2_over_x0'])
    print(json.dumps(out[str(Y)]))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'heldout.json'), 'w'), indent=1)
