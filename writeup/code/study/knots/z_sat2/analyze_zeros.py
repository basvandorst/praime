# Zero-side decomposition per class: S = -(Z1+Z2)/2 - C (explicit formula), Z_i = sum_gamma h(gamma) over L_i.
# (S^2 - P)/P = [ (1/4)(one1 + one2)  +  (1/4)(Z1^2 - one1) + (1/4)(Z2^2 - one2)  +  (1/2) Z1 Z2  +  C(Z1+Z2) + C^2 ] / P - 1
#   one-level (diagonal in zeros) | own two-point (incl. mean^2) per L | cross-L | constant (prime powers) terms.
import json, numpy as np
d = json.load(open('zeros_par.json')); rows = d['rows']
rng = np.random.default_rng(1); B = 400
for band in ([0.9, 1.1], [1.2, 2.0]):
    out = {}
    for cls in (1, 3):
        R = [r for r in rows if r['cls'] == cls and r['band'] == band]
        if not R: continue
        Z1 = np.array([r['Z1'] for r in R]); Z2 = np.array([r['Z2'] for r in R]); C = np.array([r['C1'] for r in R])
        one1 = np.array([r['one1'] for r in R]); one2 = np.array([r['one2'] for r in R]); P = np.array([r['P'] for r in R])
        S = np.array([r['S'] for r in R]); A1 = np.array([r['A1'] for r in R]); A2 = np.array([r['A2'] for r in R])
        Sz = -(Z1 + Z2) / 2 - C; A1z = -Z1 - C; A2z = -Z2 - np.array([r['C2'] for r in R])
        print('band %s class %d n=%d: explicit formula check: rms(S - Sz) %.3f vs rms S %.2f; rms(A1-A1z) %.3f rms(A2-A2z) %.3f; mean zeros %.0f/%.0f; mean first zero %.3f/%.3f' % (band, cls, len(R), np.sqrt(((S - Sz) ** 2).mean()), np.sqrt((S ** 2).mean()), np.sqrt(((A1 - A1z) ** 2).mean()), np.sqrt(((A2 - A2z) ** 2).mean()), np.mean([r['nz1'] for r in R]), np.mean([r['nz2'] for r in R]), np.mean([r['z1_1'] for r in R]), np.mean([r['z1_2'] for r in R])))
        def comps(idx):
            z1, z2, c, o1, o2, p, s = Z1[idx], Z2[idx], C[idx], one1[idx], one2[idx], P[idx], S[idx]
            tot = ((s ** 2 - p) / p).mean(); totz = ((( -(z1 + z2) / 2 - c) ** 2 - p) / p).mean()
            onel = ((o1 + o2) / 4 / p).mean(); own1 = ((z1 ** 2 - o1) / 4 / p).mean(); own2 = ((z2 ** 2 - o2) / 4 / p).mean()
            cross = (z1 * z2 / 2 / p).mean(); const = ((c * (z1 + z2) + c ** 2) / p).mean() - 1
            mean2 = ((-(z1 + z2) / 2 - c).mean() ** 2) / p.mean()
            return np.array([tot, totz, onel, own1, own2, cross, const, mean2])
        n = len(R); vals = np.array([comps(np.arange(n))] + [comps(rng.integers(0, n, n)) for _ in range(B)])
        out[cls] = vals
        names = ['V data', 'V zeros', 'one-level', 'own2pt k', 'own2pt 4k', 'cross-L', 'const', 'mean^2']
        print('  ' + '  '.join('%s %+.3f(%.3f)' % (nm, vals[0, j], vals[1:, j].std()) for j, nm in enumerate(names)))
    if 1 in out and 3 in out:
        D = out[1] - out[3]
        print('  DIFF 1-3: ' + '  '.join('%s %+.3f(%.3f)' % (nm, D[0, j], D[1:, j].std()) for j, nm in enumerate(names)))
