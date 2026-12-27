"""P0: machinery check against passlib's published figures and sections 354/357/359."""
import sys, json
import numpy as np
sys.path.insert(0, '.')
from pl import perx, narrow_set, cd_profile

d = perx(10**10)
x, u = narrow_set(d)
nar = d['narrow']
psi, pid = d['psi'], d['pid']
m = nar[pid]
out = {
 'npass': int(d['npass']), 'narrow_pass': int(nar.sum()), 'W': int(d['W']),
 'narrow_net': float(psi[m].sum()),
 'narrow_sumabsB': float(np.abs(d['B'][nar]).sum()),
 'allpass_sumabsB': float(np.abs(d['B']).sum()),
 'narrow_rms': float(np.sqrt((d['B'][nar]**2).mean())),
 'N_narrow_x': int(len(x)),
}
# sections 354/357 reference point: Y=1e8, M=2000
d8 = perx(10**8); x8, u8 = narrow_set(d8)
M, dmax = 2000, 150
c, npair = cd_profile(x8, u8, M, dmax)
ph = 2*np.pi*u8
T2 = np.array([np.cos(mm*ph).sum()**2 + np.sin(mm*ph).sum()**2 for mm in range(1, M+1)])
R = T2.sum()/(M*len(x8))
out.update(Y8_R=float(R), Y8_OD=float(R-1), Y8_dstar=int(np.argmax(c[1:])+1),
           Y8_N=int(len(x8)), Y8_P=int(d8['narrow'].sum()),
           Y8_ell=float(len(x8)/d8['narrow'].sum()), Y8_W=int(d8['W']),
           Y8_sum_cd=float(c.sum()))
print(json.dumps(out, indent=1))
json.dump(out, open('mach.json','w'), indent=1)
