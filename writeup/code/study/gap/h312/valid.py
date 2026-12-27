import numpy as np, json, sys
sys.path.insert(0, '.')
from pl import perx
d = perx(10**10)
nb = d['B'][d['narrow']]
out = dict(npass=int(d['npass']), narrow=int(d['narrow'].sum()),
           narrow_net=float(nb.sum()), narrow_abs=float(np.abs(nb).sum()),
           all_abs=float(np.abs(d['B']).sum()),
           narrow_rms=float(np.sqrt((nb**2).mean())), W=int(d['W']))
print(json.dumps(out, indent=1))
json.dump(out, open('valid.json','w'), indent=1)
