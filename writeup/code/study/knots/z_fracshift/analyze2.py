# usage: analyze2.py tag nbin factor level [V]   -> {tag}_prof{nbin}.txt / .json
import numpy as np, sys, math, json
tag, nbin, fac, LEV = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); withV = len(sys.argv) > 5
d = np.load(f'{tag}_det.npz'); K = d['K']; xc = float(d['xc']); N = int(d['N']); nk = len(K)
dets = {L: d[f'det{L}'] for L in range(1, 7)}; cnt6 = d['cnt6']
sat = json.load(open('/home/bas/praime/writeup/code/study/knots/z_sat2/sat2.json'))['rows']
sr = np.array([x['r'] for x in sat]); sv = np.array([x['V1'] for x in sat])
Vsat = lambda r: np.interp(np.log(r), np.log(sr), sv)
r = K / xc; par = K % 4
edges = 0.25 * 2 ** (np.arange(0, int(round(math.log2(36) * nbin)) + 1) / nbin); bi = np.digitize(r, edges) - 1
if withV:
    s = np.load(f'{tag}_sym.npz'); Sg = s['Sg'].astype(float); Pg = s['Pg'].astype(float); G = 32
    rng = np.random.default_rng(5); NB = 400
    def Vprof(w):
        S = w @ Sg; P = w @ Pg; P2 = (w ** 2) @ Pg; V = (S ** 2 - P2) / P
        return np.array([[V[(bi == j) & (par == pc)].mean() if ((bi == j) & (par == pc)).any() else np.nan for pc in (1, 3)] for j in range(len(edges) - 1)])
    base = Vprof(np.ones(G)); boots = np.array([Vprof(np.bincount(rng.integers(0, G, G), minlength=G).astype(float)) for _ in range(NB)]); se = boots.std(0)
rows = []; out = open(f'{tag}_prof{nbin}.txt', 'w')
out.write('# r_lo r_hi | class1: det1 det2 det3 det4 det5 det6 hits6 | class3: det1 ... det6 hits6 | Vsat | pred_1 pred_3' + (' | V_1 se V_3 se res_1 res_3 pull_1 pull_3' if withV else '') + '\n')
for j in range(len(edges) - 1):
    rm = math.sqrt(edges[j] * edges[j + 1]); rec = {'lo': edges[j], 'hi': edges[j + 1], 'r': rm}; line = '%.4f %.4f |' % (edges[j], edges[j + 1])
    for pc in (1, 3):
        m = (bi == j) & (par == pc)
        vals = [dets[L][m].mean() for L in range(1, 7)] + [cnt6[m].mean()]
        line += ' ' + ' '.join('%+.3f' % v for v in vals[:6]) + ' %6.0f |' % vals[6]
        for L in range(1, 7): rec[f'det{L}_{pc}'] = vals[L - 1]
    vs = float(Vsat(rm)); rec['Vsat'] = vs
    p1 = fac * rec[f'det{LEV}_1'] + vs; p3 = fac * rec[f'det{LEV}_3'] + vs; rec['pred_1'] = p1; rec['pred_3'] = p3
    line += ' %+.4f | %+.4f %+.4f' % (vs, p1, p3)
    if withV:
        V1, V3 = base[j]; s1, s3 = se[j]
        line += ' | %+.4f %.4f %+.4f %.4f %+.4f %+.4f %+.2f %+.2f' % (V1, s1, V3, s3, V1 - p1, V3 - p3, (V1 - p1) / s1, (V3 - p3) / s3)
        rec.update(V_1=V1, se_1=s1, V_3=V3, se_3=s3)
    out.write(line + '\n'); rows.append(rec)
out.close(); json.dump(rows, open(f'{tag}_prof{nbin}.json', 'w'), indent=0); print('written')
