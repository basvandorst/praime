# gapH106 (loop 725): phase increments along the arithmetic progressions inside a fibre (fixed q,q',a,a',M),
# and the per-(q,q',M) structure: pairs per key, partners per direction in the same-inverse family (Lemma A check),
# and the two-variable form of the phase: 2RM/(P S), P = q q', S = a sqrt(sigma_v) + a' sqrt(sigma_w).
import sys, json, math, numpy as np
from math import gcd
from collections import defaultdict
Y = float(sys.argv[1]); H = float(sys.argv[2])
R0 = math.sqrt(Y); T = Y ** (1 / 6); smax = Y ** 0.18
n_lo = (0.3 * R0 / 2) ** (2 / 3); n_hi = (6 * R0 / 2) ** (2 / 3)
qs, ps = [], []
for q in range(2, int(math.sqrt(n_hi)) + 2):
    for p in range(max(q, int(n_lo // q)), int(min(q * smax, n_hi / q)) + 2):
        n = q * p
        if p < q or p >= q * smax or n < n_lo or n > n_hi or gcd(q, p) != 1: continue
        qs.append(q); ps.append(p)
q = np.array(qs, dtype=np.int64); p = np.array(ps, dtype=np.int64); n = q * p; D = len(q)
a = np.array([pow(int(pp), -1, int(qq)) for qq, pp in zip(q, p)], dtype=np.int64)
sig = p / q; xi = 2 * a * np.sqrt(sig)
o = np.argsort(xi); x = xi[o]; eps = 1.0 / H
hi = np.searchsorted(x, x + eps, 'right')
I = []; J = []
for i in range(D):
    for k in range(i + 1, hi[i]):
        I.append(o[i]); J.append(o[k])
I = np.array(I); J = np.array(J); npairs = len(I)
M = a[I] ** 2 * p[I] * q[J] - a[J] ** 2 * p[J] * q[I]
dxi = xi[I] - xi[J]; S = a[I] * np.sqrt(sig[I]) + a[J] * np.sqrt(sig[J]); P = q[I] * q[J]
# Lemma A check: same-inverse Farey partners; predicted partner moduli divide q +- a
fam = (a[I] == a[J]) & (np.abs(p[I] * q[J] - p[J] * q[I]) == 1)
ok = 0; tot = 0
for i in np.flatnonzero(fam):
    for (u, v) in [(I[i], J[i]), (J[i], I[i])]:
        tot += 1
        if (q[u] + a[u]) % q[v] == 0 or (q[u] - a[u]) % q[v] == 0: ok += 1
out = dict(Y=Y, H=H, D=D, npairs=npairs, lemmaA_partner_divides_q_pm_a=[ok, tot])
# progressions
groups = defaultdict(list)
for i in range(npairs):
    groups[(int(q[I[i]]), int(q[J[i]]), int(a[I[i]]), int(a[J[i]]), int(M[i]))].append(i)
sizes = np.array([len(g) for g in groups.values()])
# along each progression of size >= 4: sort by p', phase phi = R0*dxi (in turns); first and second differences
d1 = []; d2 = []; frac = []; amax = []
for key, g in groups.items():
    if len(g) < 4: continue
    g = sorted(g, key=lambda i: p[I[i]])
    ph = R0 * dxi[g]
    dd = np.diff(ph); d1.extend(np.abs(dd).tolist()); d2.extend(np.abs(np.diff(dd)).tolist()); frac.extend(((dd + 0.5) % 1 - 0.5).tolist())
    amax.append(max(key[2], key[3]))
d1 = np.array(d1); d2 = np.array(d2); frac = np.array(frac); amax = np.array(amax)
# predicted step in p' along the progression: q a'^2 / g; measured
steps = []
for key, g in groups.items():
    if len(g) < 2: continue
    pp = np.sort(p[I[g]]); st = np.diff(pp); st = st[st > 0]
    if len(st): steps.append(int(st.min()))
out['progressions'] = dict(keys=int(len(sizes)), share_singletons=float(np.sum(sizes == 1) / npairs), size_ge4=int(np.sum(sizes >= 4)),
                           pairs_in_size_ge4=int(np.sum(sizes[sizes >= 4])),
                           a_max_quantiles_size_ge4=[float(v) for v in np.quantile(amax, [0.1, 0.5, 0.9])] if len(amax) else None,
                           phase_step_turns_quantiles=[float(v) for v in np.quantile(d1, [0.1, 0.5, 0.9])] if len(d1) else None,
                           phase_second_diff_quantiles=[float(v) for v in np.quantile(d2, [0.1, 0.5, 0.9])] if len(d2) else None,
                           frac_step_mean_abs=float(np.mean(np.abs(frac))) if len(frac) else None,
                           frac_step_weyl=float(abs(np.mean(np.exp(2j * np.pi * frac)))) if len(frac) else None,
                           pprime_step_quantiles=[float(v) for v in np.quantile(steps, [0.1, 0.5, 0.9])] if steps else None)
# two-variable form: for pairs in one cell and one M, phase = 2 R M /(P S): spread of S within the cell and of P
cells = np.floor(xi[I] * H).astype(np.int64)
groups2 = defaultdict(list)
for i in range(npairs): groups2[(int(cells[i]), int(M[i]))].append(i)
sz2 = np.array([len(g) for g in groups2.values()])
# derivative sizes in turns: d/dS = 2RM/(P S^2), times cell width 1/H; d/dP = 2RM/(P^2 S) per unit P
dS = 2 * R0 * np.abs(M) / (P * S ** 2) / H; dP = 2 * R0 * np.abs(M) / (P ** 2 * S)
out['two_variable'] = dict(cell_M_groups=int(len(sz2)), share_pairs_in_groups_ge2=float(np.sum(sz2[sz2 >= 2]) / npairs), max_group=int(sz2.max()),
                           phase_variation_over_cell_turns_quantiles=[float(v) for v in np.quantile(dS, [0.1, 0.5, 0.9])],
                           phase_derivative_in_P_turns_quantiles=[float(v) for v in np.quantile(dP, [0.1, 0.5, 0.9])],
                           P_quantiles=[float(v) for v in np.quantile(P, [0.1, 0.5, 0.9])], S_quantiles=[float(v) for v in np.quantile(S, [0.1, 0.5, 0.9])])
json.dump(out, open(f'progressions_{int(Y)}_{int(H)}.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
