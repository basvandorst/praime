"""wcheck.py tag T... -- POST-HOC corrected metric for clause 4 (window form = point form).
The registered metric |W/pred - 1| divides by a quantity that crosses zero; this one
measures the absolute error against the scale of W, which is what the claim is about.
    pred(p) = (h/sqrt p) Z_T(p),  h = 28.
"""
import sys, json
import numpy as np
TAG = sys.argv[1]; TS = [int(t) for t in sys.argv[2:]]
H = 28.0
d = np.load(TAG + '_prep.npz'); f = np.load(TAG + '_feat.npz')
p = d['p']
out = {}
for T in TS:
    Z, W = f['Z_T%d' % T], f['W_T%d' % T]
    n = len(W)
    pred = H / np.sqrt(p[:n].astype(float)) * Z[:n]
    err = np.abs(W - pred)
    out[T] = dict(max_abs_over_rms=float(err.max() / W.std()),
                  mean_abs_over_rms=float(err.mean() / W.std()),
                  corr=float(np.corrcoef(Z[:n], W)[0, 1]),
                  rms_W=float(W.std()), rms_pred=float(pred.std()),
                  scale_ratio=float(W.std() / pred.std()))
    print('T=%-7d max|W-pred|/rms(W) %.3e  mean %.3e  corr %.12f  rms ratio %.9f'
          % (T, out[T]['max_abs_over_rms'], out[T]['mean_abs_over_rms'],
             out[T]['corr'], out[T]['scale_ratio']), flush=True)
json.dump(out, open(TAG + '_wcheck.json', 'w'), indent=1)
