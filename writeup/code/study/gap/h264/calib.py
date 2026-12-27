"""calib.py -- detection floor of the estimator (post-hoc calibration, not registered).
A synthetic 4-valued feature that leaks the target's quartile with probability eps and is
independent otherwise.  Gives the bits actually detectable at this sample size, so that the
bound stated for the analytic feature has a scale.
"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a2'))
import lib
d = np.load('c12_prep.npz')
out = {}
for tgt in ('K2', 'K31'):
    K = d[tgt]
    q = lib.qbin(K.astype(float) + 1e-6 * np.arange(len(K)) / len(K), 4)
    rng = np.random.default_rng(41)
    out[tgt] = {}
    for eps in (0.0, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2):
        F = rng.integers(0, 4, len(K))
        leak = rng.random(len(K)) < eps
        F = np.where(leak, q, F)
        gv, nm, ns = lib.gain(K, F, nshuf=40, seed=41)
        out[tgt]['%.0e' % eps] = dict(excess=gv - nm, sd=ns, pull=(gv - nm) / ns)
        print('%-4s eps=%-8.0e excess %+9.6f  sd %.6f  pull %+6.1f' % (tgt, eps, gv - nm, ns, (gv - nm) / ns), flush=True)
json.dump(out, open('calib.json', 'w'), indent=1)
