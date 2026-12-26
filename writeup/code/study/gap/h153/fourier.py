# gapH153: Fourier coefficients c_{s,j} of Psi_s(theta) = sum_m S_{s m^2}({-m theta}); decay and Parseval. Y0 = 1e8 tables of h144.
import sys, math, json, numpy as np
from common import *
from sympy import factorint
Y0 = int(float(sys.argv[1]))
d = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Q, Pp, Nn, S, F, M, kap = (d[k] for k in ("Q", "Pp", "Nn", "S", "F", "M", "kap"))
Gt = F - kap[:, None] * M; Gt = Gt - Gt.mean(1, keepdims=True)
T = Y0 ** (1 / 6); ell = (0.5 - BETA) * math.log(Y0)
un, inv = np.unique(Nn, return_inverse=True)
def sqfree(n):
    s = 1
    for p, e in factorint(int(n)).items():
        if e % 2: s *= p
    return s
sf = np.array([sqfree(n) for n in un]); us, cinv = np.unique(sf, return_inverse=True); ms = np.sqrt(un // sf).astype(int)
Sn_grid = np.zeros((len(un), NPHI)); np.add.at(Sn_grid, inv, Gt)
NT = 4096; th = (np.arange(NT) + 0.5) / NT
def eval_row(i, phi):
    g = phi * NPHI - 0.5; i0 = np.floor(g).astype(int); w = g - i0
    return Sn_grid[i, i0 % NPHI] * (1 - w) + Sn_grid[i, (i0 + 1) % NPHI] * w
out = {}; pars_tot = 0.0; pars_j1 = 0.0; abs_tot = 0.0; abs_by_j = np.zeros(25); pow_by_j = np.zeros(25)
for jc in range(len(us)):
    idx = np.where(cinv == jc)[0]
    psi = np.zeros(NT)
    for i in idx: psi += eval_row(i, (-ms[i] * th) % 1.0)
    c = np.fft.rfft(psi) / NT          # c_j for j >= 0 (Psi real: c_{-j} = conj c_j)
    pw = 2 * np.abs(c[1:]) ** 2        # power at +-j
    pars_tot += pw.sum(); pars_j1 += pw[0]; abs_tot += 2 * np.abs(c[1:]).sum()
    abs_by_j[1:] += 2 * np.abs(c[1:25]); pow_by_j[1:] += pw[:24]
    if us[jc] in (1, 2, 3, 5, 6, 7, 10, 11, 13, 30):
        out[int(us[jc])] = dict(members=[int(x) for x in un[idx]], absc=[float(abs(c[j])) for j in range(1, 25)])
print(f"Y0={Y0:.0e}: classes {len(us)}, directions {len(Nn)}, n_max {int(un.max())}, T ell = {T*ell:.2f}")
print(f"Parseval: sum_s E Psi_s^2 (all j) = {pars_tot:.2f}; j=+-1 share {pars_j1/pars_tot:.3f}; sum |a_n| (all s, j) = {abs_tot:.2f} = {abs_tot/(T*T*ell):.3f} T^2 ell; trivial bound vs sd: {abs_tot/math.sqrt(pars_tot):.1f}")
print("power by |j| (summed over s), normalised to j=1:", np.round(pow_by_j[1:13] / pow_by_j[1], 4).tolist())
j = np.arange(2, 21); slope = np.polyfit(np.log(j), np.log(abs_by_j[2:21]), 1)[0]
print(f"decay of sum_s |c_{{s,j}}| on 2<=j<=20: fitted exponent {slope:.2f} (1/j^{-slope:.2f})")
for s, v in out.items():
    a = np.array(v['absc']); sl = np.polyfit(np.log(np.arange(2, 21)), np.log(a[1:20] + 1e-12), 1)[0]
    print(f"  s={s:3d} members n={v['members'][:6]}{'...' if len(v['members'])>6 else ''}: |c_1|={a[0]:.3f} |c_2|={a[1]:.3f} |c_3|={a[2]:.3f} |c_5|={a[4]:.3f} |c_10|={a[9]:.3f} |c_20|={a[19]:.4f}; exponent {sl:.2f}")
# single-direction profile decay (50-point grid: j <= 24 resolvable)
i = int(np.argmax(np.abs(Gt).max(1))); c = np.fft.rfft(Gt[i]) / NPHI
print(f"single profile (direction q={Q[i]},p'={Pp[i]}, lambda={2*Nn[i]**1.5/math.sqrt(Y0+1):.3f}): |c_j| j=1..8:", np.round(np.abs(c[1:9]), 4).tolist())
json.dump(dict(Y0=Y0, pars_tot=pars_tot, pars_j1=pars_j1, abs_tot=abs_tot, pow_by_j=pow_by_j.tolist(), abs_by_j=abs_by_j.tolist(), classes=out), open(f"fourier_{Y0}.json", "w"))
