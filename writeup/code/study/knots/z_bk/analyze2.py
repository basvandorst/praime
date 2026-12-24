# Per-modulus explicit-formula decomposition of S_m^W (Gaussian window, sigma = 0.25) into zero-height bands, mean-field constant, tail.
import numpy as np, math, glob
from scipy.special import digamma
d = np.load('prime_side_sig0.25.npz'); ms_all = d['ms']; S_W = d['S_W']; diag = float(d['diag_W']); ps = d['ps']; W = d['W']
Pbar = 23246.0; L0 = math.log(Pbar); sig = 0.25; pi_cell = 631.0; unit = pi_cell / Pbar
def G(x): return np.exp(-(x - L0)**2/(2*sig**2)) * np.exp(x/2) / x
xs = np.linspace(L0 - 8*sig, L0 + 8*sig, 4001); dx = xs[1]-xs[0]; Gx = G(xs)
def h(t):
    t = np.atleast_1d(t); out = np.empty(len(t))
    for i in range(0, len(t), 500): out[i:i+500] = (Gx[None,:] * np.cos(np.outer(t[i:i+500], xs))).sum(1) * dx
    return out
ts = np.linspace(-80, 80, 16001); dt = ts[1]-ts[0]; ht = h(ts)
_c0 = ht.sum()*dt/(2*np.pi); _ca = [(ht*np.real(digamma(0.25 + a/2 + 1j*ts/2))).sum()*dt/(2*np.pi) for a in (0, 1)]
def arch(q, a): return _c0*np.log(q/np.pi) + _ca[a]
# mean-field constant from even prime powers n = p^k = 1 mod 4 (chi^k = 1), p not dividing m (ignore p | m: tiny)
from sympy import primerange
C = 0.0
for p in primerange(3, 400):
    for k in range(2, 18, 2):
        x = k*math.log(p)
        if abs(x - L0) < 8*sig: C += math.log(p) * p**(-k/2) * G(x)
# odd k>=3 with p = 1 mod 4 negligible (p ~ 23: G ~ e^-22)
print('mean-field constant C (even prime powers) = %.4f ; diag sum W^2 = %.3f ; h(0) = %.4f' % (C, diag, h(0.0)[0]))
# load zeros
Z = {}
for f in sorted(glob.glob('zs_*.npz')):
    z = np.load(f, allow_pickle=True)
    for mm, z1, z2 in zip(z['m'], z['Z1'], z['Z2']): Z[int(mm)] = (z1, z2)
print('moduli with zeros:', len(Z))
sel_m = np.array(sorted(Z)); idx = np.searchsorted(ms_all, sel_m); assert (ms_all[idx] == sel_m).all()
Sact = S_W[idx]
bands = [(0, 3), (3, 8), (8, 15)]
Zb = np.zeros((len(sel_m), len(bands))); Zone = np.zeros(len(sel_m)); Zall = np.zeros(len(sel_m)); nz = np.zeros(len(sel_m))
for i, mm in enumerate(sel_m):
    z1, z2 = Z[mm]; D = mm if mm % 4 == 1 else -mm
    a1 = 0 if D > 0 else 1; a2 = 0 if -4*D > 0 else 1
    hz1 = h(z1) if len(z1) else np.zeros(0); hz2 = h(z2) if len(z2) else np.zeros(0)
    # S = 1/2 [A(D) + A(-4D)], A = -2 sum_{gamma>0} h - arch
    for j, (lo, hi) in enumerate(bands):
        Zb[i, j] = -0.5 * (2*hz1[(z1 >= lo) & (z1 < hi)].sum() + 2*hz2[(z2 >= lo) & (z2 < hi)].sum())
    Zone[i] = 0.25 * (2*(hz1**2).sum() + 2*(hz2**2).sum())   # one-level (diagonal) part of Zall^2
    Zall[i] = Zb[i].sum() - 0.5*(arch(abs(D), a1) + arch(4*abs(D), a2)); nz[i] = len(z1) + len(z2)
Zrec = Zall - C          # zeros to 15 + arch + mean field
tail = Sact - Zrec
print('per-modulus: corr(S_actual, Zrec) = %.4f ; rms tail = %.3f ; rms S = %.3f ; mean S = %.3f ; mean Zall = %.3f' % (np.corrcoef(Sact, Zrec)[0,1], tail.std(), Sact.std(), Sact.mean(), Zall.mean()))
np.savez('decomp2.npz', m=sel_m, S=Sact, Zb=Zb, Zone=Zone, Zall=Zall, C=C, tail=tail, nz=nz)
r = sel_m / Pbar
edges = [0.3,0.4,0.5,0.7,0.9,1.1,1.4,1.8,2.2,2.8,3.5,4.5,5.5,7.0]
def U(x): return x / diag / unit   # kernel units
print('\nProfile in kernel units (S^2 - diag)/diag/unit; decomposition of E[S^2]-diag:')
print('bin           n   actual  err | Z15^2-diag  tail-terms | onelevel  twopoint(conn)  mean^2 | lowlow  midmid  hihi  lowmid lowhi midhi')
for a, b in zip(edges[:-1], edges[1:]):
    s = (r >= a) & (r < b); n = s.sum()
    if n == 0: continue
    S2 = Sact[s]**2; act = U(S2.mean() - diag); err = U(S2.std()/math.sqrt(n))
    z2 = U((Zrec[s]**2).mean() - diag); tl = U((S2 - Zrec[s]**2).mean())
    one = U(Zone[s].mean()); zc = Zall[s] - Zall[s].mean(); two = U((zc**2).mean() - Zone[s].mean()); mean2 = U(Zrec[s].mean()**2)
    Zc = Zb[s] - Zb[s].mean(0); cov = Zc.T @ Zc / n
    # bootstrap s.e. of one-level and two-point parts
    rng = np.random.default_rng(1); ones = []; twos = []
    for _ in range(200):
        ii = rng.integers(0, n, n); za = Zall[s][ii]; zo = Zone[s][ii]
        ones.append(U(zo.mean())); twos.append(U(((za - za.mean())**2).mean() - zo.mean()))
    print('[%4.2f,%4.2f) %5d %7.2f %5.2f | %8.2f %9.2f | %7.2f (%4.2f) %9.2f (%4.2f) %8.2f | %6.2f %6.2f %6.2f %6.2f %6.2f %6.2f   meanS %6.2f (%4.2f)' % (a, b, n, act, err, z2, tl, one, np.std(ones), two, np.std(twos), mean2, U(cov[0,0]), U(cov[1,1]), U(cov[2,2]), U(2*cov[0,1]), U(2*cov[0,2]), U(2*cov[1,2]), Sact[s].mean(), Sact[s].std()/math.sqrt(n)))
# reference: far band [2.2, 7) as baseline for each column
s = (r >= 2.2) & (r < 7)
Zc = Zb[s] - Zb[s].mean(0); cov = Zc.T @ Zc / s.sum()
print('\nbaseline [2.2,7): onelevel %.2f twopoint %.2f ; lowlow %.2f midmid %.2f hihi %.2f lowmid %.2f lowhi %.2f midhi %.2f' % (U(Zone[s].mean()), U(((Zall[s]-Zall[s].mean())**2).mean() - Zone[s].mean()), U(cov[0,0]), U(cov[1,1]), U(cov[2,2]), U(2*cov[0,1]), U(2*cov[0,2]), U(2*cov[1,2])))
# zero statistics per bin: mean number of zeros below 3 (both L), mean lowest zero
print('\nbin  mean #zeros<3 (two L)  mean lowest gamma  mean sum h(gamma<3)')
for a, b in zip(edges[:-1], edges[1:]):
    s = (r >= a) & (r < b)
    if s.sum() == 0: continue
    low = [min(min(Z[mm][0]) if len(Z[mm][0]) else 99, min(Z[mm][1]) if len(Z[mm][1]) else 99) for mm in sel_m[s]]
    n3 = [((Z[mm][0] < 3).sum() + (Z[mm][1] < 3).sum()) for mm in sel_m[s]]
    print('[%4.2f,%4.2f)  %.3f  %.3f  %.3f' % (a, b, np.mean(n3), np.mean(low), Zb[s, 0].mean()))
