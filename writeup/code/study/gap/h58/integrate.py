"""J = int_0^inf mu^(-5/2) P_facet(mu) dmu from the RQMC tables (4 scrambles).
Grid: ln mu step 0.1 on [0.02, 30] (2^19 per scramble) + {50,100,200,400} (2^17).
Head [0, 0.02]: fitted law; tail beyond 400: (2/3) 400^(-3/2) with the 1-P correction.
Error: scatter across scrambles (se of mean), head/tail systematics, Simpson vs trapezoid.
"""
import json, glob, numpy as np
from math import pi
zeta3 = 1.2020569031595942
seeds = sorted({int(f.split('_')[1].split('.')[0]) for f in glob.glob('res?_*.json')})
tabs = {}
for s in seeds:
    rows = []
    for part in 'ABC':
        try:
            rows += json.load(open(f'res{part}_{s}.json'))
        except FileNotFoundError:
            pass
    rows.sort(key=lambda r: r['mu'])
    tabs[s] = rows
nmu = min(len(t) for t in tabs.values())
mu = np.array([r['mu'] for r in tabs[seeds[0]][:nmu]])
P = np.array([[r['P'] for r in tabs[s][:nmu]] for s in seeds])  # (seeds, nodes)
Pm = P.mean(0); Pse = P.std(0, ddof=1) / np.sqrt(len(seeds)) if len(seeds) > 1 else np.zeros_like(Pm)
print(f"seeds {seeds}, nodes {nmu}, mu range {mu[0]} .. {mu[-1]}")

def J_from(Pvec, method='simpson'):
    lm = np.log(mu); f = mu ** (-1.5) * Pvec
    # dense part: uniform step 0.1 up to 30; sparse part beyond
    dense = mu <= 30.0001
    lmd, fd = lm[dense], f[dense]
    if method == 'simpson' and (len(lmd) % 2 == 1):
        from scipy.integrate import simpson
        Jd = simpson(fd, x=lmd)
    elif method == 'simpson':
        from scipy.integrate import simpson
        Jd = simpson(fd[:-1], x=lmd[:-1]) + 0.5 * (fd[-1] + fd[-2]) * (lmd[-1] - lmd[-2])
    else:
        Jd = np.trapezoid(fd, lmd)
    # sparse part: trapezoid in ln mu from 30 to 400 (P smooth, near 1)
    sp = mu >= 29.999
    Js = np.trapezoid(f[sp], lm[sp]) if sp.sum() > 1 else 0.0
    return Jd, Js

head_mu = mu[0]
# head law: fit ln P = a - b/mu on the first 6 nodes (exponential-type decay), and a power law as alternative
k = 6
A = np.vstack([np.ones(k), -1 / mu[:k]]).T
coef = np.linalg.lstsq(A, np.log(np.maximum(Pm[:k], 1e-12)), rcond=None)[0]
a_exp, b_exp = coef
pw = np.polyfit(np.log(mu[:k]), np.log(np.maximum(Pm[:k], 1e-12)), 1)
# head integrals
from scipy.integrate import quad
head_exp = quad(lambda m: m ** -2.5 * np.exp(a_exp - b_exp / m), 0, head_mu)[0]
head_pow = quad(lambda m: m ** -2.5 * np.exp(pw[1]) * m ** pw[0], 0, head_mu)[0] if pw[0] > 1.5 else float('inf')
tail_one = (2 / 3) * mu[-1] ** -1.5
tail_defect = tail_one * (1 - Pm[-1])   # if 1-P stayed constant beyond the last node (upper bound on the correction)
Js_all = []
for s in range(len(seeds)):
    Jd, Js = J_from(P[s]); Js_all.append(Jd + Js)
Js_all = np.array(Js_all)
Jd_m, Js_m = J_from(Pm); Jd_t, Js_t = J_from(Pm, 'trap')
J_grid = Jd_m + Js_m
J = J_grid + head_exp + tail_one - 0.5 * tail_defect
err_stat = Js_all.std(ddof=1) / np.sqrt(len(seeds)) if len(seeds) > 1 else float('nan')
err_sys = abs(Jd_m + Js_m - Jd_t - Js_t) / 3 + 0.5 * tail_defect + 0.5 * abs(head_exp - min(head_pow, 2 * head_exp))
print(f"grid J (simpson) = {J_grid:.6f}; trapezoid {Jd_t + Js_t:.6f}; per-seed {np.round(Js_all, 5)}")
print(f"head [0,{head_mu}]: exp-law a={a_exp:.3f} b={b_exp:.4f} -> {head_exp:.6f}; power-law exponent {pw[0]:.2f} -> {head_pow:.6f}")
print(f"tail beyond {mu[-1]}: {tail_one:.6f} (P=1), defect bound {tail_defect:.6f}")
print(f"J = {J:.5f} +- {err_stat:.5f} (stat) +- {err_sys:.5f} (sys)")
C3 = J / (2 * zeta3); dC = np.hypot(err_stat, err_sys) / (2 * zeta3)
print(f"C_3 = {C3:.5f} +- {dC:.5f};  4 pi C_3 = {4 * pi * C3:.4f}")
# where the mass sits, and the per-node table
lm = np.log(mu); f = mu ** -1.5 * Pm
cum = np.cumsum(np.concatenate([[0], np.diff(lm) * (f[1:] + f[:-1]) / 2]))
for q in (0.01, 0.1, 0.5, 0.9, 0.99):
    print(f"  {q:.0%} of grid J below mu = {np.interp(q * cum[-1], cum, mu):.3f}")
json.dump(dict(mu=mu.tolist(), P=Pm.tolist(), Pse=Pse.tolist(), J=J, err_stat=err_stat, err_sys=err_sys, C3=C3, dC3=dC,
               head_exp=head_exp, a_exp=a_exp, b_exp=b_exp, power_exp=pw[0], tail=tail_one, tail_defect=tail_defect,
               per_seed=Js_all.tolist()), open('J_result.json', 'w'), indent=1)
# large-mu law: 1-P vs mu
big = mu >= 5
sl = np.polyfit(np.log(mu[big]), np.log(1 - Pm[big]), 1)
print(f"large-mu law: 1-P ~ mu^{sl[0]:.2f} (fit on mu>=5), 1-P at 400 = {1-Pm[-1]:.4f}")
print("small-mu nodes:", [(float(m), float(p), float(e)) for m, p, e in zip(mu[:8], Pm[:8], Pse[:8])])
