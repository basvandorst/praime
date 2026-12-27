"""P5 properly: MEDIAN error at fixed M over many random pieces per ell band,
including random (non-power-of-ten) Y as a control. Settles section 285 item 5.
"""
import json, random
from math import pi
import numpy as np
exec(open('/home/bas/praime/writeup/code/study/gap/h268/fixedm.py').read().split('res = []')[0].split('"""')[2])

def one(Y, x0, M=200):
    ell = max(2, icbrt(x0**4 // Y)); D = x0**3; Ym = Y % D
    u = np.empty(ell)
    for t in range(ell):
        u[t] = ((Ym * (x0*x0 - x0*t + t*t)) % D) / D
    Psi = u.sum() - ell/2.0
    tw = 2*np.pi*u; acc = 0.0
    for lo in range(1, M+1, 128):
        hi = min(lo+128, M+1); ms = np.arange(lo, hi)
        c = np.sin(ms[:, None]*tw[None, :]).sum(axis=1)
        acc = (-np.cumsum(c/(pi*ms)) + acc)[-1]
    mn = min(min(int(round(ui*D)), D-int(round(ui*D))) for ui in u)/D
    return ell, abs(acc - Psi), mn

random.seed(45)
rows = []
for tag, Y in [("1e12", 10**12), ("rand12", random.randrange(10**12, 2*10**12)),
               ("1e14", 10**14), ("rand14", random.randrange(10**14, 2*10**14))]:
    xm = isqrt(Y)
    for f in (0.30, 0.55, 0.90):
        es = []; ls = []; mns = []
        for _ in range(14):
            x0 = random.randrange(int(xm*f*0.97), int(xm*f*1.03))
            ell, e, mn = one(Y, x0)
            es.append(e); ls.append(ell); mns.append(mn)
        rows.append(dict(tag=tag, Y=Y, frac=f, ell=float(np.median(ls)),
                         err_med=float(np.median(es)), err_lo=float(np.min(es)),
                         err_hi=float(np.max(es)), mn_med=float(np.median(mns)),
                         n=len(es)))
        print(f"{tag} f={f} ell={np.median(ls):.0f} median err200={np.median(es):.3f}"
              f" [{np.min(es):.3f},{np.max(es):.3f}] median min||P||={np.median(mns):.2e}",
              flush=True)
json.dump(rows, open('/tmp/claude-1000/s/132649991495/scratchpad/fm2.json', 'w'))
L = np.array([r['ell'] for r in rows]); E = np.array([r['err_med'] for r in rows])
from scipy import stats
s = stats.linregress(np.log(L), np.log(E))
print(f"\nPOOLED median-err exponent in ell at M=200: {s.slope:.4f} +- {s.stderr:.4f} r={s.rvalue:.3f}")
