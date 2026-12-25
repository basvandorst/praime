# gapH127 H-A/H-C/H-E: fresh random Y at Y0: V, B (boundary lattice points), P_pure, Mix, per x-interval partial sums.
# usage: ha.py Y0 NY seed
import sys, math, json, numpy as np
Y0 = int(float(sys.argv[1])); NYS = int(sys.argv[2]); SEED = int(sys.argv[3])
sys.argv = ['x', str(Y0), '1']
src = open('hullmodel.py').read()
exec(src.split('# ---------- Pbar(lambda) on a grid')[0])
exec('# ---------- exact indicator F_v' + src.split('# ---------- exact indicator F_v')[1].split('rows = []')[0])
pg = (np.arange(NPHI) + 0.5) / NPHI
lam0 = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
Pv = np.array([np.mean([f_exact(l, s, ph, n) for ph in pg]) for l, s, n in zip(lam0, S, Nn)])
rng = np.random.default_rng(SEED); Ys = Y0 + rng.integers(0, int(200 * math.sqrt(Y0)), NYS)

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

# x-intervals of equal expected vertex count (by cumulative P_v in tangent-point order)
xv = np.sqrt(Y0 * Q / Pp)
order = np.argsort(xv); cum = np.cumsum(Pv[order]); cum /= cum[-1]
NI = 8
grp = np.empty(D, int); grp[order] = np.minimum((cum * NI).astype(int), NI - 1)
xedges = [float(xv[order][np.searchsorted(cum, k / NI)]) for k in range(NI)] + [float(xv.max())]

Vs = []; Bs = []; Ptot = []; Mtot = []; PI = []; MI = []
for Y in Ys:
    Y1 = int(Y) + 1
    V, B = hull_VB(int(Y))
    lam = 2 * Nn ** 1.5 / math.sqrt(Y1); G = 2 * np.sqrt(Nn.astype(float) * Y1); phi = (-G) % 1.0
    fv = np.array([f_exact(l, s, ph, n) for l, s, ph, n in zip(lam, S, phi, Nn)])
    Fv = np.array([F_exact(int(q), int(p), int(pb), int(n), Y1) for q, p, pb, n in zip(Q, Pp, PBAR_, Nn)], float)
    pp = fv - Pv; mm = Fv - fv
    Vs.append(V); Bs.append(B); Ptot.append(pp.sum()); Mtot.append(mm.sum())
    PI.append([pp[grp == k].sum() for k in range(NI)]); MI.append([mm[grp == k].sum() for k in range(NI)])
Vs = np.array(Vs, float); Bs = np.array(Bs, float); Ptot = np.array(Ptot); Mtot = np.array(Mtot); PI = np.array(PI); MI = np.array(MI)
def slope(x, y): return float(np.cov(x, y)[0, 1] / np.var(x, ddof=1))
def corr(x, y): return float(np.corrcoef(x, y)[0, 1])
def slope_se(x, y, nb=2000, seed=1):
    r = np.random.default_rng(seed); n = len(x); out = []
    for _ in range(nb):
        i = r.integers(0, n, n); out.append(slope(x[i], y[i]))
    return float(np.std(out))
dev = Vs - Vs.mean()
terc = np.quantile(Ptot, [1 / 3, 2 / 3])
cv = [float(np.var(dev[Ptot <= terc[0]], ddof=1)), float(np.var(dev[(Ptot > terc[0]) & (Ptot <= terc[1])], ddof=1)), float(np.var(dev[Ptot > terc[1]], ddof=1))]
res = dict(Y0=Y0, NY=NYS, seed=SEED, D=D, mean_V=float(Vs.mean()), sd_V=float(Vs.std(ddof=1)), sumPv=float(Pv.sum()),
           rms_P=float(np.sqrt(np.mean(Ptot ** 2))), rms_M=float(np.sqrt(np.mean((Mtot - Mtot.mean()) ** 2))),
           slope_M_on_P=slope(Ptot, Mtot), slope_se=slope_se(Ptot, Mtot), corr_P_M=corr(Ptot, Mtot),
           corr_P_V=corr(Ptot, Vs), corr_P_B=corr(Ptot, Bs), corr_P_BoverV=corr(Ptot, Bs / Vs), corr_V_B=corr(Vs, Bs),
           mean_B=float(Bs.mean()), sd_B=float(Bs.std(ddof=1)), condvar_terciles=cv, se_corr=1 / math.sqrt(NYS),
           xedges=xedges, intervals=[])
for k in range(NI):
    p = PI[:, k]; m = MI[:, k]; other = Ptot - p
    res['intervals'].append(dict(k=k, ndirs=int((grp == k).sum()), rms_P=float(np.sqrt(np.mean(p ** 2))), slope_same=slope(p, m), se_same=slope_se(p, m, 500),
                                 corr_same=corr(p, m), slope_other=slope(other, m), corr_other=corr(other, m)))
print(json.dumps({k: v for k, v in res.items() if k != 'intervals'}, indent=None, default=lambda o: round(o, 4) if isinstance(o, float) else o))
for r in res['intervals']: print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
json.dump(dict(res=res, Y=[int(y) for y in Ys], V=Vs.tolist(), B=Bs.tolist(), P=Ptot.tolist(), M=Mtot.tolist(), PI=PI.tolist(), MI=MI.tolist()),
          open(f'ha_{Y0}_{NYS}_{SEED}.json', 'w'))
