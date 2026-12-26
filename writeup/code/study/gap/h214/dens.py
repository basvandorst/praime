"""h214: the horocycle parameter's sampling density is Y-independent.
Pass j covers beta' = Y/x^2 - j from 1 down to 0 over x in (sqrt(Y/(j+1)), sqrt(Y/j)].
Columns per unit beta' in pass j: |dx/dbeta'| = x^3/(2Y) = (Y/(j+u))^{3/2}/(2Y),
so the density over the circle is rho(u) prop. sum_j (j+u)^{-3/2}, free of Y."""
import numpy as np, json, jet
J = (1, 2, 3)   # Y/x^2 runs 4 -> 1 on the top octave
u = np.linspace(0, 1, 200001)
rho = sum((j + u) ** -1.5 for j in J)
cdf = np.cumsum(rho); cdf = cdf / cdf[-1]
D_pred = float(np.max(np.abs(cdf - u)))
out = dict(rho0=float(rho[0]), rho1=float(rho[-1]), rho_ratio=float(rho[0] / rho[-1]),
           D_star_predicted=D_pred, argmax=float(u[np.argmax(np.abs(cdf - u))]))
meas = {}
for Y in (10**8, 10**10, 3 * 10**9, 7 * 10**8):
    x = jet.octave(Y); al, bp, g, rx, r2, x, x2 = jet.jet(Y, x)
    v = np.sort(bp); n = v.size; i = np.arange(1, n + 1)
    meas[str(Y)] = float(max(np.max(i / n - v), np.max(v - (i - 1) / n)))
out['D_star_measured'] = meas
print(json.dumps(out, indent=1))
json.dump(out, open('dens.json', 'w'), indent=1)
