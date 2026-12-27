import sys, json
sys.path.insert(0, '.')
from narrow import narrow_u
d = narrow_u(10**10)
out = dict(npass=d['npass'], narrow=d['nnarrow'], net=d['net'],
           narrow_sabs=d['sabs'], narrow_rms=d['rms'], all_sabs=d['allsabs'],
           Nsize=int(len(d['u'])), X=d['X'], W=d['W'])
print(json.dumps(out, indent=1))
