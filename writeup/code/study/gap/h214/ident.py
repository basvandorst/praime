"""h214: the discrete defect IS a sawtooth sum (proved identity, checked).
For alpha, b in [0,1):  1[alpha >= 1-b] - b = psi(alpha) - psi(alpha+b),  psi(t) = {t} - 1/2.
Hence V' - sum_x b_x = sum_x [psi(alpha_x) - psi(alpha_x + b_x)] exactly."""
import numpy as np, json, jet
psi = lambda t: np.mod(t, 1.0) - 0.5
out = {}
for Y in (10**8, 10**10):
    x = jet.octave(Y); r = jet.best_exact(Y, x, w0=32)
    al, b = r['alpha'], r['b']
    lhs = float(r['ind'].sum() - b.sum())
    rhs = float((psi(al) - psi(al + b)).sum())
    out[str(Y)] = dict(defect=lhs, sawtooth=rhs, err=abs(lhs - rhs),
                       sum_psi_alpha=float(psi(al).sum()),
                       sum_psi_tilt=float(psi(al + b).sum()),
                       b_max=float(b.max()), b_mean=float(b.mean()))
    print(Y, json.dumps(out[str(Y)]))
json.dump(out, open('ident.json', 'w'), indent=1)
