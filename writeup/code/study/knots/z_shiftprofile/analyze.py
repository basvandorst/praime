# usage: analyze.py tag mode   mode = det (deterministic profile only) | full (measured V too)
# Output: {tag}_{mode}_prof12.txt (1/12-octave), {tag}_{mode}_bands6.txt (1/6-octave), per k mod 4 class.
import numpy as np, sys, math, json
tag, mode = sys.argv[1], sys.argv[2]
d = np.load(f'{tag}_det.npz'); K = d['K']; xc = float(d['xc']); N = int(d['N'])
C1 = d['C1'].astype(np.float64); C2 = d['C2'].astype(np.float64); T2 = d['T2'].astype(np.float64)
G = 32; Ng = np.bincount(d['grp'], minlength=G).astype(float)
if mode == 'full':
    s = np.load(f'{tag}_sym.npz'); Sg = s['Sg'].astype(np.float64); Pg = s['Pg'].astype(np.float64)
else:
    Pg = np.tile((Ng / 1.0)[:, None], (1, len(K)))  # P_k ~ N (p | k negligible)
r = K / xc; par = K % 4
rng = np.random.default_rng(5); NB = 300
def stats(w):
    P = w @ Pg
    c1 = w @ C1; c12 = (w ** 2) @ C1; t2 = w @ T2; n22 = (w ** 2) @ C2
    o = {'det1': (c1 ** 2 - c12) / P, 'det2': (t2 ** 2 - n22) / P, 'det': ((c1 + t2) ** 2 - c12 - n22) / P, 'c1': c1, 'c2': w @ C2}
    if mode == 'full':
        S = w @ Sg; P2 = (w ** 2) @ Pg; o['V'] = (S ** 2 - P2) / P
    return o
names = ['V', 'det1', 'det2', 'det'] if mode == 'full' else ['det1', 'det2', 'det']
def table(nbin):
    edges = 0.25 * 2 ** (np.arange(0, int(round(math.log2(36) * nbin)) + 1) / nbin)
    bi = np.digitize(r, edges) - 1
    def prof(w):
        o = stats(w); rows = []
        for j in range(len(edges) - 1):
            row = []
            for p_ in (1, 3):
                m = (bi == j) & (par == p_)
                row += [o[n][m].mean() if m.any() else np.nan for n in names]
            rows.append(row)
        return np.array(rows)
    base = prof(np.ones(G))
    boots = np.array([prof(np.bincount(rng.integers(0, G, G), minlength=G).astype(float)) for _ in range(NB)])
    se = boots.std(0)
    # class difference 1 - 3 with bootstrap
    nn = len(names)
    D = base[:, :nn] - base[:, nn:]; Dse = (boots[:, :, :nn] - boots[:, :, nn:]).std(0)
    with open(f'{tag}_{mode}_prof{nbin}.txt', 'w') as f:
        f.write('# r_lo r_hi ' + ' '.join(f'{n}_1 se' for n in names) + ' ' + ' '.join(f'{n}_3 se' for n in names) + ' ' + ' '.join(f'D{n} se' for n in names) + ' n1 n3\n')
        for j in range(len(edges) - 1):
            n1 = int(((bi == j) & (par == 1)).sum()); n3 = int(((bi == j) & (par == 3)).sum())
            f.write('%.4f %.4f ' % (edges[j], edges[j + 1]) + ' '.join('%+.4f %.4f' % (base[j, i], se[j, i]) for i in range(2 * nn)) + ' ' + ' '.join('%+.4f %.4f' % (D[j, i], Dse[j, i]) for i in range(nn)) + ' %d %d\n' % (n1, n3))
    return edges, base, se, D, Dse
table(12); table(6)
print('written')
