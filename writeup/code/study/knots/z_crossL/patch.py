# Recompute the zero sums of the two L-functions whose pari zero list (default divz) missed a close pair; divz = 32.
import json, math, numpy as np, cypari2
d = json.load(open('crossL_rows.json')); rows = d['rows']; TAUS = d['TAUS']; SIG = 0.1
pari = cypari2.Pari(); pari.allocatemem(600_000_000)
def G_of(z, u0):
    u = np.linspace(u0 - 0.45, u0 + 0.45, 3001); du = u[1] - u[0]; base = np.exp(-0.5 * ((u - u0) / SIG) ** 2) / u * np.exp(u / 2)
    return 2 * (base[None, :] * np.cos(np.outer(z, u))).sum(1) * du
for r in rows:
    if r['k'] in (551381, 561469):
        DD = -4 * r['D']; z = np.array([float(t) for t in pari('lfunzeros(lfuncreate(%d), 40, 32)' % DD)]); r['nz2'] = len(z); r['patched'] = True
        for tau in TAUS: r['Z2_%g' % tau] = float(G_of(z, tau * math.log(r['k'])).sum())
        print('patched', r['k'], 'A2x', round(r['A2x_1'], 3), 'A2z', round(-r['Z2_1'] - r['C2_1'], 3))
json.dump(d, open('crossL_rows.json', 'w'))
