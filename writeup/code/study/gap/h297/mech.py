"""Main experiment: P1-P8 at one scale. Usage: mech.py <exp> <nY> <out.json>"""
import sys, json, math, numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h294")
from runlib import block, trimmed_B, spearman_lag

exp, nY, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rng = np.random.default_rng(294)
base = 10 ** exp
Ys = [int(base + rng.integers(1, base // 8)) for _ in range(nY)]
res = {'exp': exp, 'Ys': Ys, 'per_Y': []}

for Y in Ys:
    d = block(Y)
    nar = d['narrow']
    idx = np.where(nar)[0]
    # x-adjacent pairs of narrow runs
    adj = idx[1:][(idx[1:] - idx[:-1]) == 1]
    i0 = adj - 1
    Bn = d['B'][nar]
    r1, npair = spearman_lag(Bn, 1)
    row = {'Y': Y, 'nruns': int(d['nr']), 'nnarrow': int(nar.sum()),
           'nadj': int(len(adj)), 'same_k': float((d['k'][i0] == d['k'][adj]).mean()) if len(adj) else None,
           'rho': {str(h): spearman_lag(Bn, h)[0] for h in (1, 2, 3, 5, 10)},
           'npair': npair}
    # P5 guard band
    row['trim'] = {}
    for g in (0, 1, 2, 3, 5):
        Bt, Lt = trimmed_B(d, g)
        keep = nar & (Lt > 0)
        row['trim'][str(g)] = {'rho1': spearman_lag(Bt[keep], 1)[0], 'nkeep': int(keep.sum())}
    # P6 block-sum variance, raw B
    b = Bn - Bn.mean()
    g0 = float((b * b).mean())
    rho1 = row['rho']['1']
    row['blockvar'] = {}
    for ell in (2, 4, 8, 16, 32):
        m = len(b) // ell
        if m < 8:
            continue
        s = b[:m * ell].reshape(m, ell).sum(axis=1)
        obs = float(s.var()) / g0
        pred = ell * (1 + 2 * rho1) - 2 * rho1
        row['blockvar'][str(ell)] = {'obs': obs, 'pred': pred, 'rel': (obs - pred) / pred, 'm': m}
    # P2 incomplete arc  /  P7 crease tie gap
    if len(adj):
        prod = d['B'][i0] * d['B'][adj]
        rp = d['L'][i0] % np.maximum(d['k'][i0], 1)
        arc = np.minimum(rp, d['k'][i0] - rp) / d['k'][i0]
        def sp(u, v):
            n = len(u)
            ru = np.empty(n); ru[np.argsort(u, kind='stable')] = np.arange(n)
            rv = np.empty(n); rv[np.argsort(v, kind='stable')] = np.arange(n)
            ru -= ru.mean(); rv -= rv.mean()
            den = math.sqrt((ru * ru).sum() * (rv * rv).sum())
            return float((ru * rv).sum() / den) if den > 0 else float('nan')
        row['P2_arc'] = sp(prod, arc)
        # tie gap at the seam: both k's evaluated at the last x of run p
        b_i = d['en'][i0]
        be, ga = d['beta'][b_i], d['gamma'][b_i]
        def f(kk):
            t = np.mod(kk * be, 1.0)
            return kk * kk * ga + np.minimum(t, 1.0 - t)
        T = np.abs(f(d['k'][i0]) - f(d['k'][adj])) / (d['k'][i0] ** 2 * ga)
        row['P7_tie'] = sp(prod, T)
        row['nprod'] = int(len(prod))
        row['tie_med'] = float(np.median(T))
    # P8 first eighth vs rest
    cut = d['X'] + (d['X'] // 8)
    for tag, sel in (('first8', d['xc'] <= cut), ('rest', d['xc'] > cut)):
        s = nar & sel
        row[tag] = {'rho1': spearman_lag(d['B'][s], 1)[0], 'n': int(s.sum())}
    res['per_Y'].append(row)

def pool(f):
    v = [f(r) for r in res['per_Y']]
    v = [x for x in v if x is not None and not (isinstance(x, float) and math.isnan(x))]
    return float(np.mean(v)) if v else None

res['pooled'] = {
    'rho1': pool(lambda r: r['rho']['1']),
    'rho2': pool(lambda r: r['rho']['2']),
    'rho3': pool(lambda r: r['rho']['3']),
    'rho5': pool(lambda r: r['rho']['5']),
    'rho10': pool(lambda r: r['rho']['10']),
    'same_k': pool(lambda r: r['same_k']),
    'P2_arc': pool(lambda r: r.get('P2_arc')),
    'P7_tie': pool(lambda r: r.get('P7_tie')),
    'trim': {g: pool(lambda r, g=g: r['trim'][g]['rho1']) for g in ('0', '1', '2', '3', '5')},
    'first8': pool(lambda r: r['first8']['rho1']),
    'rest': pool(lambda r: r['rest']['rho1']),
    'npair_med': float(np.median([r['npair'] for r in res['per_Y']])),
    'nprod_med': float(np.median([r.get('nprod', 0) for r in res['per_Y']])),
}
json.dump(res, open(out, 'w'), indent=1)
p = res['pooled']
print("exp=%d  nY=%d  npair_med=%.0f  nprod_med=%.0f" % (exp, nY, p['npair_med'], p['nprod_med']))
print("  rho lag 1,2,3,5,10 : %.4f %.4f %.4f %.4f %.4f" % (p['rho1'], p['rho2'], p['rho3'], p['rho5'], p['rho10']))
print("  same-k frac        : %.4f" % p['same_k'])
print("  P2 arc (expect 0)  : %+.4f   P7 tie: %+.4f   3/sqrt(n)=%.4f" % (p['P2_arc'], p['P7_tie'], 3/math.sqrt(p['nprod_med'])))
print("  trim g=0,1,2,3,5   : %s" % " ".join("%+.4f" % p['trim'][g] for g in ('0','1','2','3','5')))
print("  first8 %.4f  rest %.4f" % (p['first8'], p['rest']))
for ell in ('2','4','8','16','32'):
    rr = [r['blockvar'][ell]['rel'] for r in res['per_Y'] if ell in r['blockvar']]
    if rr: print("  blockvar ell=%-2s rel err median %+.3f" % (ell, float(np.median(rr))))
