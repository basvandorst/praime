# usage: analyze.py in.npz mode(bands|profile) [band spec: b:rlo:rhi,...]
import numpy as np, sys, json, math
d = np.load(sys.argv[1]); mode = sys.argv[2]
K = d['K']; xc = float(d['xc']); N = int(d['N']); Sg = d['Sg'].astype(np.float64); Pg = d['Pg'].astype(np.float64); bs = list(d['bs'])
r = K / xc; par = K % 4
rng = np.random.default_rng(5); G = 32; NB = 200
def stats(w, b, cls=None):
    if cls is not None:
        w = w.copy(); w[16:] *= (cls == 1); w[:16] *= (cls == 5)
    S = w @ Sg; P = w @ Pg; P2 = (w ** 2) @ Pg
    V = (S ** 2 - P2) / P
    out = {'V': V}
    if b is not None:
        C1 = d[f'C1_{b}'].astype(np.float64); T2 = d[f'T2_{b}'].astype(np.float64); N2 = d[f'N2_{b}'].astype(np.float64)
        c1 = w @ C1; c12 = (w ** 2) @ C1; t2 = w @ T2; n22 = (w ** 2) @ N2
        out['Vdet'] = (c1 ** 2 - c12) / P; out['Vdet2'] = (t2 ** 2 - n22) / P; out['cross'] = 2 * c1 * (S - c1) / P; out['c1'] = c1
    return out
def weights():
    cnt = np.bincount(rng.integers(0, G, G), minlength=G); return cnt.astype(float)
if mode == 'bands':
    specs = [(int(s.split(':')[0]), float(s.split(':')[1]), float(s.split(':')[2])) for s in sys.argv[3].split(',')]
    res = {}
    for b, lo, hi in specs:
        for p_ in (1, 3):
            m = (par == p_) & (r >= lo) & (r < hi)
            def comb(w):
                o = stats(w, b); o1 = stats(w, b, 1); o5 = stats(w, b, 5)
                X = (o1['V'][m].mean() + o5['V'][m].mean()) / 2 - o['V'][m].mean()
                return np.array([o['V'][m].mean(), o['Vdet'][m].mean(), o['Vdet2'][m].mean(), o['cross'][m].mean(), o['c1'][m].mean(), X, o1['V'][m].mean(), o5['V'][m].mean()])
            base = comb(np.ones(G)); boots = np.array([comb(weights()) for _ in range(NB)]); se = boots.std(0)
            names = ['V', 'Vdet', 'Vdet2', 'cross', 'c1mean', 'X', 'V_cls1', 'V_cls5']
            key = f'b{b}_[{lo},{hi}]_k{p_}mod4'
            res[key] = {n: (float(base[i]), float(se[i])) for i, n in enumerate(names)}; res[key]['nk'] = int(m.sum())
            print(key, 'nk', int(m.sum()), ' '.join('%s=%+.4f(%.4f)' % (n, base[i], se[i]) for i, n in enumerate(names)))
    json.dump(res, open(sys.argv[1].replace('.npz', '_bands.json'), 'w'), indent=1)
else:
    edges = 2 ** (np.arange(math.floor(math.log2(r.min()) * 24), math.ceil(math.log2(r.max()) * 24) + 1) / 24)
    bi = np.digitize(r, edges) - 1
    def prof(w):
        V = stats(w, None)['V']
        rows = []
        for j in range(len(edges) - 1):
            rows.append([V[(bi == j) & (par == 1)].mean() if ((bi == j) & (par == 1)).any() else np.nan, V[(bi == j) & (par == 3)].mean() if ((bi == j) & (par == 3)).any() else np.nan])
        return np.array(rows)
    base = prof(np.ones(G)); boots = np.array([prof(weights()) for _ in range(NB)]); se = boots.std(0)
    with open(sys.argv[1].replace('.npz', '_profile.txt'), 'w') as f:
        f.write('# r_center V1 se1 V3 se3 n1 n3\n')
        for j in range(len(edges) - 1):
            rc = math.sqrt(edges[j] * edges[j + 1]); n1 = int(((bi == j) & (par == 1)).sum()); n3 = int(((bi == j) & (par == 3)).sum())
            f.write('%.4f %+.5f %.5f %+.5f %.5f %d %d\n' % (rc, base[j, 0], se[j, 0], base[j, 1], se[j, 1], n1, n3))
    np.save(sys.argv[1].replace('.npz', '_boots.npy'), boots); np.save(sys.argv[1].replace('.npz', '_edges.npy'), edges)
    # Vdet per b window
    for b in bs:
        o = stats(np.ones(G), b)
        for p_ in (1, 3):
            m = (par == p_) & (r >= b * 0.92) & (r <= b * 1.09)
            print('b=%d window [%.2f,%.2f] k=%d mod 4: V=%+.4f Vdet=%+.4f Vdet2=%+.4f cross=%+.4f c1mean=%.2f nk=%d' % (b, b * 0.92, b * 1.09, p_, o['V'][m].mean(), o['Vdet'][m].mean(), o['Vdet2'][m].mean(), o['cross'][m].mean(), o['c1'][m].mean(), m.sum()))
    print('profile written')
