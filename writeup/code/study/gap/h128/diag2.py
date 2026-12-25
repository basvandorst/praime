# conditional-mean test: pooled over directions with lambda in [0.8, 4], bin by phi (both sign conventions), compare mean F with mean f
import sys, math, numpy as np
sys.argv = ['x', '1e7', '1']
src = open('hullmodel.py').read()
exec(src.split('# ---------- Pbar(lambda) on a grid')[0])
exec('# ---------- exact indicator F_v' + src.split('# ---------- exact indicator F_v')[1].split('rows = []')[0])
rng = np.random.default_rng(9); Ys = Y0 + rng.integers(0, int(2000 * math.sqrt(Y0)), 60)
sel = np.where((2 * Nn ** 1.5 / math.sqrt(Y0) > 0.8) & (2 * Nn ** 1.5 / math.sqrt(Y0) < 4))[0]
print('directions in lambda [0.8,4]:', len(sel))
F_all = []; fm_all = []; fp_all = []; phi_all = []
for Y in Ys:
    Y1 = int(Y) + 1
    lam = 2 * Nn ** 1.5 / math.sqrt(Y1); G = 2 * np.sqrt(Nn.astype(float) * Y1); phim = (-G) % 1.0; phip = G % 1.0
    for i in sel:
        F_all.append(F_exact(int(Q[i]), int(Pp[i]), int(PBAR_[i]), int(Nn[i]), Y1))
        fm_all.append(f_exact(lam[i], S[i], phim[i], Nn[i])); fp_all.append(f_exact(lam[i], S[i], phip[i], Nn[i])); phi_all.append(phim[i])
F_all = np.array(F_all, float); fm = np.array(fm_all); fp = np.array(fp_all); ph = np.array(phi_all)
print('mean F', F_all.mean().round(4), 'mean f(-G)', fm.mean().round(4), 'mean f(+G)', fp.mean().round(4))
print('corr(F, f(-G)) =', np.corrcoef(F_all, fm)[0, 1].round(4), ' corr(F, f(+G)) =', np.corrcoef(F_all, fp)[0, 1].round(4))
for lo in np.arange(0, 1, 0.1):
    m = (ph >= lo) & (ph < lo + 0.1)
    print(f"phi(-G) in [{lo:.1f},{lo+0.1:.1f}): n={m.sum():5d} mean F={F_all[m].mean():.4f} mean f(-G)={fm[m].mean():.4f} mean f(+G)={fp[m].mean():.4f}")
# residual test: E[F - f | f-bin]
r = F_all - fm
for lo in np.arange(0, 1, 0.2):
    m = (fm >= lo) & (fm < lo + 0.2)
    if m.sum(): print(f"f in [{lo:.1f},{lo+0.2:.1f}): n={m.sum():5d} mean(F-f)={r[m].mean():+.4f} +- {r[m].std()/math.sqrt(m.sum()):.4f}")
