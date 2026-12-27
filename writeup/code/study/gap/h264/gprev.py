"""gprev.py -- clause 3 repair: section 2's '0.323 bits' row is the feature gprev_mod30,
not gprev_min20.  Measure both at 1e12 and 1e13 for a like-for-like comparison."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a2'))
import lib
out = {}
for tag in ('c12', 'c13'):
    d = np.load(tag + '_prep.npz')
    out[tag] = {}
    for tgt in ('K2', 'K31'):
        K = d[tgt]
        for name, F in (('gprev_mod30', d['gprev'] % 30), ('gprev_min20', np.minimum(d['gprev'], 20))):
            gv, nm, ns = lib.gain(K, F, nshuf=40, seed=41)
            out[tag].setdefault(tgt, {})[name] = dict(gain=gv, null=nm, sd=ns, excess=gv - nm)
            print('%s %-4s %-12s excess %+8.5f  (%.1f sd)' % (tag, tgt, name, gv - nm, (gv - nm) / ns), flush=True)
json.dump(out, open('gprev.json', 'w'), indent=1)
