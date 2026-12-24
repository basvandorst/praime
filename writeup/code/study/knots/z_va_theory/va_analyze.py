# Analyse the zeros run: explicit-formula fidelity, V_A per bin from the sampled k (direct and from zeros), height split, model comparison.
import json, math, numpy as np, sys
d = json.load(open(sys.argv[1])); R = d['rows']; P0 = d['P0']
usp = {(round(m['lo'], 3)): m for m in json.load(open('va_usp.json'))}
meas = {(round(m['lo'], 3)): m for m in json.load(open('va_measure_s0.10.json'))}
A = np.array([r['A'] for r in R]); pred = np.array([r['pred'] for r in R]); P = np.array([r['P'] for r in R])
print('explicit formula per k: n=%d corr=%.5f rms(A-pred)=%.3f rms(A)=%.2f  (T=%.0f)' % (len(R), np.corrcoef(A, pred)[0, 1], np.sqrt(np.mean((A - pred) ** 2)), np.sqrt(np.mean(A ** 2)), d['T']))
edges = np.geomspace(0.02, 9.0, 25)
print('\n bin            n   V_A(direct) se  | V_A(zeros)  | USp   Poisson | parts of E[A^2]/P: g<2  2-6  6-12  >12  cross | measured(all k) se_boot')
chi_usp = 0; chi_poi = 0; nb = 0
labels = ['<2', '2-6', '6-12', '>12']
for i in range(len(edges) - 1):
    lo = round(edges[i], 3); sel = [r for r in R if edges[i] <= r['r'] < edges[i + 1]]
    if not sel: continue
    a = np.array([r['A'] for r in sel]); p = np.array([r['P'] for r in sel]); pz = np.array([r['pred'] for r in sel])
    parts = np.array([r['parts'] for r in sel]); c = np.array([r['const'] for r in sel])
    v = (a ** 2 - p) / p; vz = (pz ** 2 - p) / p
    tot = parts.sum(1) + c  # = pred
    diagparts = [(parts[:, j] ** 2).mean() / p.mean() for j in range(4)]
    cross = (tot ** 2).mean() / p.mean() - sum(diagparts) - (c ** 2).mean() / p.mean()
    m = meas.get(lo); u = usp.get(lo)
    print(' [%.3f,%.3f) %4d  %+.4f %.4f | %+.4f | %+.4f %+.4f | %.3f %.3f %.3f %.3f %+.3f | %+.4f %.4f' % (
        edges[i], edges[i + 1], len(sel), v.mean(), v.std() / math.sqrt(len(sel)), vz.mean(), u['usp'], u['poisson'],
        diagparts[0], diagparts[1], diagparts[2], diagparts[3], cross, m['VA'], m['se_boot']))
    if m['se_boot'] > 0:
        chi_usp += ((m['VA'] - u['usp']) / m['se_boot']) ** 2; chi_poi += ((m['VA'] - u['poisson']) / m['se_boot']) ** 2; nb += 1
print('\nchi^2 of measured (all k, bootstrap se) vs models over %d bins: USp %.1f  Poisson %.1f' % (nb, chi_usp, chi_poi))
for name, lo, hi in [('low r<0.153', 0.02, 0.153), ('near 0.33-0.91', 0.329, 0.911), ('peak 0.91-1.17', 0.911, 1.174), ('dip 1.17-1.95', 1.174, 1.954), ('2-3.3', 1.954, 3.251), ('exc 4.2-7', 4.194, 6.977)]:
    ms = [meas[round(e, 3)] for e in edges[:-1] if lo - 2e-3 <= e < hi - 2e-3]; us = [usp[round(e, 3)] for e in edges[:-1] if lo - 2e-3 <= e < hi - 2e-3]
    wsum = sum(1 / m['se_boot'] ** 2 for m in ms); vm = sum(m['VA'] / m['se_boot'] ** 2 for m in ms) / wsum; vu = np.mean([u['usp'] for u in us])
    print(' %-16s measured %+.4f +- %.4f   USp %+.4f   diff %+.4f (%.1f se)' % (name, vm, wsum ** -0.5, vu, vm - vu, (vm - vu) * math.sqrt(wsum)))
