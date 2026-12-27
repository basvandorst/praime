"""P2: block scaling at fixed Y.  gamma ~ c^-3 so W ~ c while Y^(1/6) is fixed."""
import numpy as np, math, sys, json
sys.path.insert(0, '.')
from pl import perx, narrow_set
from od import cd_profile

Y = 10**8; M = 2000
out = {}
for c in (1.0, 2.0, 4.0):
    d = perx(Y, Xf=c, Xf_hi=2*c)
    x, u, pid, kk = narrow_set(d)
    N = len(x); P = int(d['narrow'].sum()); ell = N / P; W = int(d['W'])
    dmax = int(4*ell) + 10
    cc, _ = cd_profile(x, u, M, dmax)
    ds = int(np.argmax(cc[1:]) + 1)
    out[str(c)] = dict(c=c, N=N, P=P, ell=ell, W=W, dstar=ds, OD=float(cc.sum()),
                       d_over_W=ds/W, d_over_ell=ds/ell, d_over_Y16=ds/Y**(1/6),
                       top6=[int(i) for i in np.argsort(-cc[1:])[:6] + 1])
    r = out[str(c)]
    print(f"c={c}: N={N} P={P} l={ell:.2f} W={W} d*={ds}  d*/W={r['d_over_W']:.3f} "
          f"d*/l={r['d_over_ell']:.3f} d*/Y^(1/6)={r['d_over_Y16']:.3f} OD={r['OD']:.4f} top6={r['top6']}")
json.dump(out, open('blocks.json','w'), indent=1)
