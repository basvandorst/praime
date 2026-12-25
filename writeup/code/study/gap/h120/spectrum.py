# pure spectrum of V(Y) versus that of the model pure part P(Y): Fourier coefficients at the pure frequencies
# e(2 sqrt(n (Y+1))), n <= n_max, over NYS random integer Y in [Y0, Y0 + 200 sqrt Y0]; control frequencies e(2 sqrt((n+1/2)(Y+1))).
import sys, math, json, numpy as np
Y0 = int(float(sys.argv[1])); NYS = int(sys.argv[2])
sys.argv = ['x', str(Y0), '1']
src = open('hullmodel.py').read()
exec(src.split('# ---------- Pbar(lambda) on a grid')[0])
pg = (np.arange(NPHI) + 0.5) / NPHI
lam0 = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
Pv = np.array([np.mean([f_exact(l, s, ph, n) for ph in pg]) for l, s, n in zip(lam0, S, Nn)])
rng = np.random.default_rng(44); Ys = np.sort(Y0 + rng.integers(0, int(200 * math.sqrt(Y0)), NYS))
V = []; P = []
for Y in Ys:
    Y1 = int(Y) + 1
    lam = 2 * Nn ** 1.5 / math.sqrt(Y1); G = 2 * np.sqrt(Nn.astype(float) * Y1); phi = (-G) % 1.0
    P.append(sum(f_exact(l, s, ph, n) for l, s, ph, n in zip(lam, S, phi, Nn)) - Pv.sum()); V.append(hull_V(int(Y)))
V = np.array(V, float); P = np.array(P); Vc = V - V.mean(); Pc = P - P.mean()
ns = np.unique(Nn)
def spec(x, nn):
    ph = 2 * np.sqrt(np.outer(nn, Ys + 1.0))            # (n, Y)
    A = (np.exp(-2j * math.pi * ph) * x[None, :]).mean(1)
    return np.abs(A) ** 2
SV = spec(Vc, ns.astype(float)); SP = spec(Pc, ns.astype(float)); SVc = spec(Vc, ns + 0.5); SPc = spec(Pc, ns + 0.5)
cross = (np.exp(-2j * math.pi * 2 * np.sqrt(np.outer(ns.astype(float), Ys + 1.0))) * Vc[None, :]).mean(1) * np.conj((np.exp(-2j * math.pi * 2 * np.sqrt(np.outer(ns.astype(float), Ys + 1.0))) * Pc[None, :]).mean(1))
res = dict(Y0=Y0, NY=NYS, n_freqs=len(ns), var_V=float(Vc.var()), var_P=float(Pc.var()), corr_V_P=float(np.corrcoef(V, P)[0, 1]),
           noise_floor_V=float(Vc.var() / NYS), noise_floor_P=float(Pc.var() / NYS),
           sum_SV_pure=float(SV.sum()), sum_SV_control=float(SVc.sum()), sum_SP_pure=float(SP.sum()), sum_SP_control=float(SPc.sum()),
           ratio_V_pure_over_control=float(SV.sum() / SVc.sum()), ratio_P_pure_over_control=float(SP.sum() / SPc.sum()),
           share_var_V_at_pure=float(2 * (SV.sum() - SVc.sum()) / Vc.var()), share_var_P_at_pure=float(2 * (SP.sum() - SPc.sum()) / Pc.var()),
           cross_real_sum=float(cross.real.sum()), cross_vs_varP=float(2 * cross.real.sum() / Pc.var()))
print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items()}))
top = np.argsort(SP)[::-1][:8]
print('top P-frequencies n, SP, SV, noise:', [(int(ns[i]), round(float(SP[i]), 2), round(float(SV[i]), 2)) for i in top], round(float(Vc.var() / NYS), 3))
json.dump(res, open(f'spectrum_{Y0}_{NYS}.json', 'w'), indent=1)
