"""mi.py tag out.json [T1 T2 ...] -- held-out log-loss gain of the analytic features.
Estimator: gap/a2/lib.py `gain`, unchanged (cross-fitted half split, shrinkage m=20,
K capped at the 0.99 quantile, nshuf shuffled nulls).  Binning: a2 `qbin`.
"""
import sys, os, json, math, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a2'))
import lib

TAG, OUT = sys.argv[1], sys.argv[2]
TS = [int(t) for t in sys.argv[3:]]
NSHUF = 40
H = 28.0
t0 = time.time()
d = np.load(TAG + '_prep.npz'); f = np.load(TAG + '_feat.npz')
p, K = d['p'], {'K2': d['K2'], 'K31': d['K31']}
gprev = d['gprev']
res = {'N': int(len(p)), 'span': d['span'].tolist(), 'mean_gap': float(d['g'].mean()),
       'H_g_plugin': lib.plug_entropy(d['g']), 'T_list': TS, 'curve': {}, 'control': {}}

def rec(name, feat, tgt, idx=None):
    kk = K[tgt] if idx is None else K[tgt][idx]
    gv, nm, ns = lib.gain(kk, feat, nshuf=NSHUF, seed=41)
    res.setdefault('curve' if name.startswith(('Z', 'W')) else 'control', {})
    bucket = res['curve'] if name.startswith(('Z', 'W')) else res['control']
    bucket.setdefault(tgt, {})[name] = dict(gain=gv, null=nm, sd=ns, excess=gv - nm,
                                            pull=(gv - nm) / ns if ns else 0.0)
    print('  %-16s %-4s gain %+8.5f null %+8.5f sd %.5f  excess %+8.5f (%.1f sd)'
          % (name, tgt, gv, nm, ns, gv - nm, (gv - nm) / ns if ns else 0), flush=True)

for tgt in ('K2', 'K31'):
    print('target', tgt, flush=True)
    for T in TS:
        Z = f['Z_T%d' % T]
        rec('Z_T%d_b4' % T, lib.qbin(Z, 4), tgt)
        rec('Z_T%d_b8' % T, lib.qbin(Z, 8), tgt)
        rec('Zfake_T%d_b4' % T, lib.qbin(f['Zf_T%d' % T], 4), tgt)
        W = f['W_T%d' % T]
        rec('W_T%d_b4' % T, lib.qbin(W, 4), tgt, idx=slice(0, len(W)))
    rec('pos_b4', lib.qbin(p.astype(float), 4), tgt)
    rec('pmod30', p % 30, tgt)
    rec('gprev_min20', np.minimum(gprev, 20), tgt)

# clause 4: window form = point form, exactly
w4 = {}
for T in TS:
    Z, W = f['Z_T%d' % T], f['W_T%d' % T]
    n = len(W)
    pred = H / np.sqrt(p[:n].astype(float)) * Z[:n]
    eps = np.abs(W / pred - 1.0)
    c1, c2 = lib.qbin(Z[:n], 4), lib.qbin(W, 4)
    w4[T] = dict(max_rel_err=float(eps.max()), med_rel_err=float(np.median(eps)),
                 code_disagree=int((c1 != c2).sum()), n=int(n),
                 corr=float(np.corrcoef(Z[:n], W)[0, 1]))
    print('T=%-7d window=point: max rel err %.3e  median %.3e  codes differ %d/%d  corr %.12f'
          % (T, eps.max(), np.median(eps), (c1 != c2).sum(), n, w4[T]['corr']), flush=True)
res['window_eq_point'] = w4

# clause 6: are the quantile bins of Z_T contiguous blocks of p?
cg = {}
for T in TS:
    c = lib.qbin(f['Z_T%d' % T], 4)
    o = np.argsort(p)
    cs = c[o]
    jumps = int((np.diff(cs) != 0).sum())          # 3 if the bins are contiguous blocks
    # points not in the majority block of their bin, as a fraction
    bad = 0
    for b in range(4):
        pos = np.nonzero(cs == b)[0]
        if len(pos):
            runs = np.split(pos, np.nonzero(np.diff(pos) != 1)[0] + 1)
            bad += len(pos) - max(len(r) for r in runs)
    cg[T] = dict(jumps=jumps, not_in_main_run=int(bad), frac=float(bad / len(cs)))
    print('T=%-7d bin jumps in p order %-7d  points off the main run %d (%.4f%%)'
          % (T, jumps, bad, 100 * bad / len(cs)), flush=True)
res['bin_contiguity'] = cg
res['seconds'] = time.time() - t0
json.dump(res, open(OUT, 'w'), indent=1)
print('wrote', OUT, round(res['seconds'], 1), 's')
