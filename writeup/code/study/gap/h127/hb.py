# gapH127 H-B: consecutive Y: V, B, P_pure, Mix.  usage: hb.py Y0 Ystart count
import sys, math, json, numpy as np
Y0 = int(float(sys.argv[1])); YS = int(sys.argv[2]); CNT = int(sys.argv[3])
sys.argv = ['x', str(Y0), '1']
src = open('hullmodel.py').read()
exec(src.split('# ---------- Pbar(lambda) on a grid')[0])
exec('# ---------- exact indicator F_v' + src.split('# ---------- exact indicator F_v')[1].split('rows = []')[0])
pg = (np.arange(NPHI) + 0.5) / NPHI
lam0 = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
Pv = np.array([np.mean([f_exact(l, s, ph, n) for ph in pg]) for l, s, n in zip(lam0, S, Nn)])
def hull_VB(Y):
    z = Y ** BETA; A = Y ** 0.5
    a = np.arange(int(math.floor(z)) + 1, int(math.floor(A)) + 1, dtype=np.int64)
    b = (Y // a) + 1
    hull = []
    for p in zip(a.tolist(), b.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            if (q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0]) <= 0: hull.pop()
            else: break
        hull.append(p)
    B = 1 + sum(math.gcd(hull[i + 1][0] - hull[i][0], abs(hull[i + 1][1] - hull[i][1])) for i in range(len(hull) - 1))
    return len(hull), B
out = dict(Y=[], V=[], B=[], P=[], M=[])
for Y in range(YS, YS + CNT):
    Y1 = Y + 1
    V, B = hull_VB(Y)
    lam = 2 * Nn ** 1.5 / math.sqrt(Y1); G = 2 * np.sqrt(Nn.astype(float) * Y1); phi = (-G) % 1.0
    fv = np.array([f_exact(l, s, ph, n) for l, s, ph, n in zip(lam, S, phi, Nn)])
    Fv = np.array([F_exact(int(q), int(p), int(pb), int(n), Y1) for q, p, pb, n in zip(Q, Pp, PBAR_, Nn)], float)
    out['Y'].append(Y); out['V'].append(V); out['B'].append(B); out['P'].append(float((fv - Pv).sum())); out['M'].append(float((Fv - fv).sum()))
json.dump(dict(out, sumPv=float(Pv.sum()), n=[int(x) for x in Nn], Pv=Pv.tolist()), open(f'hb_{YS}_{CNT}.json', 'w'))
print('done', YS, CNT, np.mean(out['V']), np.std(out['V']))
