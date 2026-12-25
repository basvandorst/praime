# locality of the pure/mixed cancellation: per lambda band and per x-half and per n-group, slope of Mix_B on P_B
import sys, math, json, numpy as np
Y0 = int(float(sys.argv[1])); NYS = int(sys.argv[2])
sys.argv = ['x', str(Y0), '1']
src = open('hullmodel.py').read()
exec(src.split('# ---------- Pbar(lambda) on a grid')[0])
exec('# ---------- exact indicator F_v' + src.split('# ---------- exact indicator F_v')[1].split('rows = []')[0])
pg = (np.arange(NPHI) + 0.5) / NPHI
lam0 = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
Pv = np.array([np.mean([f_exact(l, s, ph, n) for ph in pg]) for l, s, n in zip(lam0, S, Nn)])
rng = np.random.default_rng(33); Ys = Y0 + rng.integers(0, int(200 * math.sqrt(Y0)), NYS)
xv = np.sqrt(Y0 * Q / Pp)
groups = {'lam<1': lam0 < 1, 'lam 1-2': (lam0 >= 1) & (lam0 < 2), 'lam 2-4': (lam0 >= 2) & (lam0 < 4), 'lam 4-10': (lam0 >= 4) & (lam0 < 10), 'lam>10': lam0 >= 10,
          'x low half': xv < math.sqrt(Y0 ** 0.41 * Y0 ** 0.5), 'x high half': xv >= math.sqrt(Y0 ** 0.41 * Y0 ** 0.5), 'q=1': Q == 1, 'q=2,3': (Q >= 2) & (Q <= 3), 'q>=4': Q >= 4,
          'n squarefree-ish odd': (Nn % 2 == 1), 'n even': (Nn % 2 == 0)}
PB = {g: [] for g in groups}; MB = {g: [] for g in groups}; Ptot = []; Mtot = []; Vs = []
for Y in Ys:
    Y1 = int(Y) + 1
    lam = 2 * Nn ** 1.5 / math.sqrt(Y1); G = 2 * np.sqrt(Nn.astype(float) * Y1); phi = (-G) % 1.0
    fv = np.array([f_exact(l, s, ph, n) for l, s, ph, n in zip(lam, S, phi, Nn)])
    Fv = np.array([F_exact(int(q), int(p), int(pb), int(n), Y1) for q, p, pb, n in zip(Q, Pp, PBAR_, Nn)], float)
    pp = fv - Pv; mm = Fv - fv
    Ptot.append(pp.sum()); Mtot.append(mm.sum()); Vs.append(Fv.sum())
    for g, msk in groups.items(): PB[g].append(pp[msk].sum()); MB[g].append(mm[msk].sum())
Ptot = np.array(Ptot); Mtot = np.array(Mtot); Vs = np.array(Vs)
def slope(x, y): return float(np.cov(x, y)[0, 1] / np.var(x, ddof=1))
def corr(x, y): return float(np.corrcoef(x, y)[0, 1])
res = dict(Y0=Y0, NY=NYS, sd_V=float(Vs.std(ddof=1)), rms_P=float(np.sqrt(np.mean(Ptot ** 2))), rms_M=float(np.sqrt(np.mean((Mtot - Mtot.mean()) ** 2))),
           slope_M_on_P=slope(Ptot, Mtot), corr_P_M=corr(Ptot, Mtot), slope_V_on_P=slope(Ptot, Vs), corr_P_V=corr(Ptot, Vs), se_corr=1 / math.sqrt(NYS))
print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in res.items()}))
res['groups'] = {}
for g in groups:
    p = np.array(PB[g]); m = np.array(MB[g]); other = Ptot - p
    r = dict(ndirs=int(groups[g].sum()), rms_P=float(np.sqrt(np.mean(p ** 2))), slope_M_on_P_same=slope(p, m), corr_same=corr(p, m), slope_M_on_P_other=slope(other, m), corr_other=corr(other, m),
             corr_PB_V=corr(p, Vs))
    res['groups'][g] = r
    print(g, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
json.dump(res, open(f'locality_{Y0}_{NYS}.json', 'w'), indent=1)
