"""P1: re-verify h180/h280's published figures with h280's passlib (not rebuilt)."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'h280'))
from passlib import block_passages

d = block_passages(10**10, 1.0)
nar = d['narrow']
out = dict(npass=int(d['npass']), narrow=int(nar.sum()),
           tilt_net=float(d['B'].sum()),
           narrow_net=float(d['B'][nar].sum()),
           sum_absB=float(np.abs(d['B'][nar]).sum()),
           rms=float(np.sqrt((d['B'][nar]**2).mean())),
           resolved_net=float(d['B'][~nar].sum()),
           resolved_absB=float(np.abs(d['B'][~nar]).sum()))
print(json.dumps(out, indent=1))
json.dump(out, open('valid2.json','w'), indent=1)
