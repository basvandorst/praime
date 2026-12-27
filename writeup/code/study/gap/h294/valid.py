"""P1: re-verify h180's published figures using h280's passlib (not rebuilt)."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'h280'))
import numpy as np
from passlib import block_passages

d = block_passages(10**10, 1.0)
nar = d['narrow']; B = d['B']
out = {
  "npass": int(d['npass']),
  "n_narrow": int(nar.sum()),
  "narrow_net": float(B[nar].sum()),
  "narrow_sumabs": float(np.abs(B[nar]).sum()),
  "resolved_net": float(B[~nar].sum()),
  "resolved_sumabs": float(np.abs(B[~nar]).sum()),
  "C_tilt": float(B.sum()),
  "rms": float(np.sqrt((B[nar]**2).mean())),
  "W": int(d['W']), "X": int(d['X']),
}
print(json.dumps(out, indent=1))
ref = {"npass":961, "n_narrow":956, "C_tilt":-91.096, "narrow_net":-17.42,
       "narrow_sumabs":636.53, "rms":1.0389, "resolved_net":-73.676, "resolved_sumabs":150.31}
print("\n-- against h180 --")
for k,v in ref.items():
    o = out[k]
    ok = (o==v) if isinstance(v,int) else abs(o-v) < 0.01*max(1,abs(v))
    print("%-16s ref %-12s got %-14s %s" % (k, v, round(o,4) if isinstance(o,float) else o, "OK" if ok else "DIFF"))
json.dump(out, open("valid.json","w"), indent=1)
