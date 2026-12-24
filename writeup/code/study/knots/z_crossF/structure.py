# F(a,b) from a lattice file, with group bootstrap; tabulate over (m,d) = ((a+b)/2, a-b); fit models.
import sys, math, numpy as np
L = np.load(sys.argv[1]); tag = sys.argv[2]
nc = int(L['nc']); G = int(L['G']); nmin = int(L['nmin']); pairs = [tuple(p) for p in L['pairs']]; Ng = L['Ng']; cnt = L['cnt']
cross = L['cross_u'].astype(float); Pu = L['Pu'].astype(float); NB = cross.shape[1]
AMIN = int(sys.argv[3]) if len(sys.argv) > 3 else -14
def profile(mult):
    Nb = (mult * Ng).sum(axis=1); num = {}; den = {}
    for pi, (i, j) in enumerate(pairs):
        X = np.einsum('g,h,ngh->n', mult[i], mult[j], cross[pi])
        if i == j: X = X - np.einsum('g,ng->n', mult[i] ** 2, Pu[i])
        for nn in range(NB):
            if cnt[nn] == 0: continue
            n = nn + nmin; a, b = n - i, n - j
            if min(a, b) < AMIN: continue
            for key in ((a, b), (b, a)) if a != b else ((a, b),):
                num[key] = num.get(key, 0.0) + X[nn]; den[key] = den.get(key, 0.0) + cnt[nn] * math.sqrt(Nb[i] * Nb[j])
    return {key: num[key] / den[key] for key in num}
F0 = profile(np.ones((nc, G))); keys = sorted(F0)
rng = np.random.default_rng(11); NBOOT = 150; B = {k: [] for k in keys}
for b in range(NBOOT):
    mult = np.array([np.bincount(rng.integers(0, G, G), minlength=G) for _ in range(nc)], dtype=float)
    Fb = profile(mult)
    for k in keys: B[k].append(Fb.get(k, np.nan))
SE = {k: np.nanstd(B[k]) for k in keys}
np.savez(tag + '_F.npz', keys=np.array(keys), F=np.array([F0[k] for k in keys]), SE=np.array([SE[k] for k in keys]))
# table over (m, d)
print('# F(a,b) with a=n-i, b=n-j (sixth-octave offsets of k relative to the two cells). m2 = a+b (twice the mean offset), d = a-b.')
md = {}
for (a, b) in keys:
    if a >= b: md[(a + b, a - b)] = (F0[(a, b)], SE[(a, b)])
ds = sorted(set(d for (_, d) in md)); m2s = sorted(set(m for (m, _) in md))
print('m2\\d ' + ' '.join('%7d' % d for d in ds if d <= 14))
for m2 in m2s:
    row = []
    for d in ds:
        if d > 14: continue
        v = md.get((m2, d)); row.append('%+6.3f' % v[0] if v and v[1] < 0.3 else '   .   ')
    print('%4d  ' % m2 + ' '.join(row))
print('# standard errors (group bootstrap)')
for m2 in m2s:
    row = []
    for d in ds:
        if d > 14: continue
        v = md.get((m2, d)); row.append('%6.3f' % v[1] if v else '   .  ')
    print('%4d  ' % m2 + ' '.join(row))
