# Round 211, independent check of r211.py (registration: writeup/data/study/preregister/round211.txt).
# Differences: zeros found here by a sign scan of Z(t) and root-finding (25 digits), zeta' by numerical
# differentiation, Hurwitz zeta by its binomial series in c, tails as zeta(s) minus a partial sum, SVD with
# another LAPACK driver, prime product cut at 5e6, E1 as Gamma(0, z). Compares with r211.json.
# Post hoc parts are marked POST HOC.
import os, json
import numpy as np, scipy.linalg as sla
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, '..', '..', 'data', 'study', 'r211.json')))
OUT = os.path.join(HERE, '..', '..', 'data', 'study', 'r211_check.json')
mp.mp.dps = 25
res = {}

# zeros by sign scan
ts = [mp.mpf(10) + mp.mpf(k) / 20 for k in range(int((396.6 - 10) * 20))]
zv = [mp.siegelz(t) for t in ts]
gam = [mp.findroot(mp.siegelz, (ts[i], ts[i + 1]), solver='anderson') for i in range(len(ts) - 1) if zv[i] * zv[i + 1] < 0]
assert len(gam) == 200, len(gam)
rho = [mp.mpc(0.5, g) for g in gam]
zd = [mp.diff(mp.zeta, r) for r in rho]
w = [r / z for r, z in zip(rho, zd)]
res['n_zeros'] = len(gam); res['gamma_200'] = float(gam[-1])
print('zeros found: 200, gamma_200 = %.6f, max |zeta(rho)| = %.1e' % (gam[-1], max(abs(mp.zeta(r)) for r in rho)))

# D1 on a generic finitely supported eps (non-tautological check of the first-order formula)
rng = np.random.default_rng(5)
eps = [mp.mpf(float(x)) * mp.mpf('1e-6') for x in rng.uniform(-1, 1, 10)]
worst = 0
for j in range(5):
    D = lambda s: mp.zeta(s) + sum((n + eps[n - 1]) ** (-s) - mp.mpf(n) ** (-s) for n in range(1, 11))
    z = mp.findroot(D, rho[j])
    pred = rho[j] * sum(eps[n - 1] * mp.mpf(n) ** (-rho[j] - 1) for n in range(1, 11)) / zd[j]
    worst = max(worst, float(abs((z - rho[j]) - pred) / abs(pred)))
res['D1_generic_eps_relerr'] = worst
print('D1, random eps on n <= 10 of size 1e-6, zeros 1-5: max relative error of d rho = %.2e' % worst)
# power case, nonlinear: zeros of zeta((1+c)s) are rho/(1+c)
c = mp.mpf('1e-6')
z = mp.findroot(lambda s: mp.zeta((1 + c) * s), rho[0])
res['power_case'] = float(abs((z - rho[0]) / c + rho[0]))
print('power case: |(rho(c) - rho)/c + rho| = %.1e (c = 1e-6)' % res['power_case'])

# Hurwitz by the binomial series: zeta(s, 1+c) = sum_k (-c)^k (s)_k/k! zeta(s+k)
def hur(s, c, K=10):
    return sum((-c) ** k * mp.rf(s, k) / mp.factorial(k) * mp.zeta(s + k) for k in range(K))
c = mp.mpf('1e-3'); worst = 0; nreal = 0
for j in range(20):
    z = mp.findroot(lambda s: hur(s, c), rho[j])
    ref = mp.mpc(*J['I']['R2'][j]['root_c1e-3'])
    worst = max(worst, float(abs(z - ref)))
    pred = rho[j] * mp.zeta(rho[j] + 1) / zd[j]
    worst_p = abs(pred - mp.mpc(*J['I']['R2'][j]['pred']))
    assert worst_p < 1e-10
    nreal += abs(pred.real) > 0.01 * abs(pred)
res['hurwitz_root_diff'] = worst; res['R2c_count'] = int(nreal)
res['R2a_max'] = max(r['err_sym'] for r in J['I']['R2']); res['R2b_max'] = max(r['err_one'] for r in J['I']['R2'])
res['E1_sign_agree'] = sum((r['pred'][0] > 0) == (r['S'] > 0) for r in J['I']['R2'])
print('Hurwitz roots at c = 1e-3 (binomial series) against r211: max diff %.1e; R2a max %.1e, R2b max %.4f, R2c %d/20; E1 sign agreement %d/20' % (
    worst, res['R2a_max'], res['R2b_max'], nreal, res['E1_sign_agree']))

# matrices
N = 30
def build(points, K, M=200):
    B = np.zeros((M, N + K))
    for j in range(M):
        s = points[j]; zs = mp.zeta(s)
        pw = [mp.mpf(n) ** (-s) for n in range(1, N + 1)]
        for n in range(N):
            B[j, n] = float(mp.re(w[j] * pw[n]))
        for k in range(1, K + 1):
            B[j, N + k - 1] = float(mp.re(w[j] * pw[k - 1] * (zs - sum(pw[:N // k]))))
    return B
sv = lambda X: sla.svd(X, compute_uv=False, lapack_driver='gesvd')
Bc = build(rho, 30)
cols3 = list(range(N + 3))
rows = []
for r in J['I']['R3']:
    M = r['M']
    s = sv(Bc[:M, :N]); sc = sv(Bc[:M][:, cols3])
    d = max(abs(s[-1] / s[-2] - r['B_s1_over_s2']) / r['B_s1_over_s2'], abs(sc[-4] / sc[0] - r['Bc_s4_over_smax']) / r['Bc_s4_over_smax'])
    rows.append({'M': M, 'B_s1_over_s2': float(s[-1] / s[-2]), 'Bc_s3_over_smax': float(sc[-3] / sc[0]),
                 'Bc_s4_over_smax': float(sc[-4] / sc[0]), 'rel_diff_to_r211': float(d)})
    print('M=%3d  B s1/s2 = %.4f  Bc s3/smax = %.1e  s4/smax = %.4e  (relative difference to r211: %.1e)' % (
        M, s[-1] / s[-2], sc[-3] / sc[0], sc[-4] / sc[0], d))
res['R3'] = rows
# POST HOC 1: complete with K tail columns, K = 3, 10, 15, 30 (M = 200): how far is s_(K+1) from generic?
ph = []
for K in (3, 5, 10, 15, 30):
    sc = sv(Bc[:, :N + K])
    ph.append({'K': K, 's_K_over_smax': float(sc[-K] / sc[0]), 's_K+1_over_smax': float(sc[-K - 1] / sc[0]),
               's_K+2_over_smax': float(sc[-K - 2] / sc[0])})
    print('POST HOC completion K=%2d (M=200): s_K/smax = %.1e, s_(K+1)/smax = %.4f, s_(K+2)/smax = %.4f' % (
        K, sc[-K] / sc[0], sc[-K - 1] / sc[0], sc[-K - 2] / sc[0]))
res['posthoc_completion'] = ph
# POST HOC 3: the power direction lambda_n = n^(1+c), eta_n = ln n, with its tail -zeta'(s) - sum_{n<=N} ln n n^-s:
# d rho = -c rho exactly, so its residual is Re(-rho) = -1/2 per zero (motion along the line, slow drift off it).
Lcol = np.array([float(mp.re(w[j] * (-zd[j] - sum(mp.log(n) * mp.mpf(n) ** (-rho[j]) for n in range(2, N + 1))))) for j in range(200)])
X = np.hstack([Bc[:, :N + 30], Lcol[:, None]])
v = np.concatenate([np.log(np.arange(1, N + 1.0)), np.zeros(30), [1.0]])
sx = sv(X)
res['posthoc_power'] = {'residual_range': [float((X @ v).min()), float((X @ v).max())],
                        'rayleigh_over_smax': float(np.linalg.norm(X @ v) / np.linalg.norm(v) / sx[0]),
                        's31_over_smax': float(sx[-31] / sx[0]), 's32_over_smax': float(sx[-32] / sx[0]),
                        's33_over_smax': float(sx[-33] / sx[0]), 'smax': float(sx[0])}
print('POST HOC power direction (M=200, all 30 dilations completed + log tail): residual of (ln n; 1) in [%.6f, %.6f];'
      ' Rayleigh/smax = %.2e; s_31/smax = %.2e, s_32/smax = %.4f, s_33/smax = %.4f; smax = %.1f' % (
      res['posthoc_power']['residual_range'][0], res['posthoc_power']['residual_range'][1], res['posthoc_power']['rayleigh_over_smax'],
      sx[-31] / sx[0], sx[-32] / sx[0], sx[-33] / sx[0], sx[0]))
# without the log tail: overlap of the lowest non-null right singular vector with the truncated log vector
U0, s0_, V0 = sla.svd(Bc[:, :N + 30], full_matrices=False, lapack_driver='gesvd')
nullsp = V0[-30:]; low = V0[-31]
lv = np.concatenate([np.log(np.arange(1, N + 1.0)), np.zeros(30)]); lv -= nullsp.T @ (nullsp @ lv); lv /= np.linalg.norm(lv)
res['posthoc_power']['overlap_low_vector_log'] = float(abs(low @ lv))
print('   overlap of the lowest non-null singular vector (K = 30) with the truncated log vector (null space projected out): %.4f' % abs(low @ lv))
# registered shifted control (rho + 0.1) and POST HOC 2: shift along the line (rho + 0.1 i)
for name, sh in (('real', mp.mpf('0.1')), ('imag', mp.mpc(0, '0.1'))):
    Bs = build([r + sh for r in rho], 3)
    out = []
    for M in (60, 100, 150, 200):
        s = sv(Bs[:M]); out.append(float(s[-1] / s[0]))
    res['shift_' + name] = out
    print('shifted control %s 0.1: s1/smax for M = 60, 100, 150, 200:' % name, ' '.join('%.2e' % x for x in out))
resid = [float(mp.re(w[j] * mp.zeta(rho[j] + mp.mpf('0.1')))) for j in range(200)]
res['shift_real_residual_range'] = [min(resid), max(resid)]
print('   residual of the completed scaling vector at rho + 0.1: Re(w zeta(rho + 0.1)) in [%.4f, %.4f] (0.1 Re rho = 0.05)' % (min(resid), max(resid)))
# R4
A = Bc[:, :N] / np.arange(1, N + 1.0)
sens = (A ** 2).sum(0)
res['R4_slope'] = float(np.polyfit(np.log(np.arange(1, N + 1.0)), np.log(sens), 1)[0])
U, s, Vt = sla.svd(A, full_matrices=False, lapack_driver='gesvd')
res['R4_top_weight'] = float((Vt[0][:3] ** 2).sum()); res['R4_share_n<=3'] = float(sens[:3].sum() / sens.sum())
print('R4 slope %.4f (r211 %.4f), top weight on n <= 3: %.4f, share of total sensitivity in n <= 3: %.4f' % (
    res['R4_slope'], J['I']['R4']['slope'], res['R4_top_weight'], res['R4_share_n<=3']))

# part P with P = 5e6
P = 5_000_000
sv_ = np.ones(P + 1, bool); sv_[:2] = False
for i in range(2, int(P ** 0.5) + 1):
    if sv_[i]: sv_[i * i::i] = False
p = np.nonzero(sv_)[0].astype(float)
th, g0 = 0.75, 17.0; s0 = complex(th, g0); a = 2 / s0
pc = p + p ** th * (a.real * np.cos(g0 * np.log(p)) - a.imag * np.sin(g0 * np.log(p)))
E1 = lambda z: mp.gammainc(0, z)
def Fhat(s):
    raw = 0j
    for i in range(0, len(p), 100000):
        q, qc = p[i:i + 100000], pc[i:i + 100000]
        raw += np.sum(np.log(1 - q ** (-s)) - np.log(1 - qc ** (-s)))
    L = mp.log(P); sm = mp.mpc(s); am = mp.mpc(a); s0m = mp.mpc(s0)
    t1 = -(sm / 2) * (am * E1((sm - s0m) * L) + mp.conj(am) * E1((sm - mp.conj(s0m)) * L))
    b = sm + 1 - 2 * th
    t2 = sm * (sm + 1) / 2 * (abs(am) ** 2 / 2 * E1(b * L) + am ** 2 / 4 * E1((b - 2j * g0) * L) + mp.conj(am) ** 2 / 4 * E1((b + 2j * g0) * L))
    return np.exp(raw + complex(t1 + t2))
out = []
for eta in (0.04, 0.01, 0.005, 0.01j):
    ref = [r for r in J['P']['near_s0'] if r['eta'] == [complex(eta).real, complex(eta).imag]][0]
    f = Fhat(s0 + eta) / eta; fr = complex(*ref['Fhat_over_eta'])
    out.append({'eta': str(eta), 'Fhat_over_eta_5e6': [f.real, f.imag], 'rel_diff': abs(f / fr - 1)})
    print('C2 eta=%-6s Fhat/eta at P = 5e6: %+.5f%+.5fi   at 2e7: %+.5f%+.5fi   relative difference %.2e' % (eta, f.real, f.imag, fr.real, fr.imag, abs(f / fr - 1)))
res['C2'] = out
# the limit: linear extrapolation of Fhat/eta in eta (eta = 0.01, 0.005) from r211
g = lambda e: complex(*[r for r in J['P']['near_s0'] if r['eta'] == [e, 0.0]][0]['Fhat_over_eta'])
lim = 2 * g(0.005) - g(0.01)
res['limit_Fhat_over_eta'] = [lim.real, lim.imag]
zs0 = complex(mp.zeta(mp.mpc(s0)))
res['zeta_s0'] = [zs0.real, zs0.imag]; res['planted_derivative'] = abs(lim * zs0)
print('limit of Fhat/eta (linear extrapolation): %+.4f%+.4fi, modulus %.4f; zeta(s0) = %+.4f%+.4fi; |(zeta F)\'(s0)| = %.4f' % (
    lim.real, lim.imag, abs(lim), zs0.real, zs0.imag, abs(lim * zs0)))
json.dump(res, open(OUT, 'w'), indent=1)
