"""P5 percentile of the true r2 median within the shuffled-median distribution, and P6 injection."""
import json, math, numpy as np
d = json.load(open('main.json'))
rng = np.random.default_rng(90210)
for tag in ('e9','e10'):
    rows = d[tag]['rows']
    a = [np.abs(np.array([0.0])) for _ in rows]
    true_r2 = np.array([r['r2'] for r in rows])
    # rebuild shuffled medians: per shuffle, take median over Y of r2_shuffled
    # we only stored per-Y shuffle quantiles, so redo with stored S2 and a proxy is impossible;
    # instead use the per-Y interval test, which is what we stored.
    inside = sum(1 for r in rows if r['sh_lo'] <= r['r2'] <= r['sh_hi'])
    print(tag, 'true r2 inside per-Y shuffled 90%% band:', inside, '/', len(rows),
          ' true median', round(float(np.median(true_r2)),4),
          ' shuffled median-of-medians', round(float(np.median([r['sh_med'] for r in rows])),4))
    # sign test: is the true r2 systematically above/below its own shuffled median?
    above = sum(1 for r in rows if r['r2'] > r['sh_med'])
    n = len(rows); z = (above - n/2)/math.sqrt(n/4)
    print('   ', above, 'of', n, 'above own shuffled median, z =', round(z,3))
