import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from passlib import block_passages
d = block_passages(10**10, 1.0)
nar = d['narrow']
print(json.dumps(dict(
    X=d['X'], W=d['W'], npass=d['npass'], n_narrow=int(nar.sum()),
    C_tilt=round(float(d['B'].sum()), 3),
    narrow_net=round(float(d['B'][nar].sum()), 3),
    narrow_sumabs=round(float(np.abs(d['B'][nar]).sum()), 2),
    narrow_rms=round(float(np.sqrt((d['B'][nar]**2).mean())), 4),
    resolved_net=round(float(d['B'][~nar].sum()), 3),
    resolved_sumabs=round(float(np.abs(d['B'][~nar]).sum()), 2)), indent=0))
print("h180 published (X=1e5): npass 961, narrow 956, C_tilt -91.1, narrow_net -17.4, sumabs 637, rms 1.04, resolved_net -73.7, resolved_sumabs 150.3")
