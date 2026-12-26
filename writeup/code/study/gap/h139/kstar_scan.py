#!/usr/bin/env python3
# gapH139: exact deciding offset k*(beta') for the local model (h133 Lemma 1 / h135):
# heights h_k = floor(alpha - k beta' + k^2 gamma), |k| <= W = 1.5R+3, gamma = 4/R^2.
# a(beta') = inf alpha with strict vertex at 0 (Lemma I); k* = the k whose threshold t_k = 1 - {c_k} equals a.
# Scan: uniform beta' grid + neighbourhoods of rationals p/q (q <= Q). Report max |k*| and the attaining beta'.
import numpy as np, json, sys, time
from fractions import Fraction
R = float(sys.argv[1]); M = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
Q = int(sys.argv[3]) if len(sys.argv) > 3 else 40
gamma = 4.0 / R**2; W = int(1.5 * R) + 3
ks = np.arange(-W, W + 1); kp = ks[ks > 0]; kn = -ks[ks < 0]

def status(alpha, bp):
    a = alpha[:, None]; b = bp[:, None]
    hp = np.floor(a - kp[None, :] * b + kp[None, :]**2 * gamma)
    hn = np.floor(a + kn[None, :] * b + kn[None, :]**2 * gamma)
    h0 = np.floor(a)
    sR = ((hp - h0) / kp[None, :]).min(axis=1)
    sL = (-(hn - h0) / kn[None, :]).max(axis=1)
    return sR > sL + 1e-12

def a_and_kstar(bp):
    n = len(bp); b = bp[:, None]
    c = -ks[None, :] * b + ks[None, :]**2 * gamma
    traw = 1.0 - np.mod(c, 1.0)                       # threshold of k (index j <-> ks[j])
    t = np.sort(traw, axis=1)
    t = np.concatenate([np.zeros((n, 1)), t, np.ones((n, 1))], axis=1)
    lo = np.zeros(n, int); hi = np.full(n, t.shape[1] - 1)
    for _ in range(int(np.ceil(np.log2(t.shape[1]))) + 1):
        mid = (lo + hi) // 2
        al = np.minimum(t[np.arange(n), mid] + 1e-9, 1 - 1e-12)
        st = status(al, bp)
        hi = np.where(st, mid, hi); lo = np.where(st, lo, np.minimum(mid + 1, hi))
    a = t[np.arange(n), hi]
    # deciding offset: the k whose threshold equals a (ties: take the smallest |k|)
    match = np.abs(traw - a[:, None]) < 1e-12
    absk = np.where(match, np.abs(ks)[None, :], 10**9)
    kstar_abs = absk.min(axis=1)
    kstar_abs = np.where((a <= 0) | (a >= 1), 0, kstar_abs)
    # signed k* (smallest |k| matching; sign of that k)
    idx = absk.argmin(axis=1); kstar = np.where(kstar_abs > 0, ks[idx], 0)
    return a, kstar

def scan(bps):
    out_a = []; out_k = []
    for i in range(0, len(bps), 400):
        a, k = a_and_kstar(bps[i:i + 400]); out_a.append(a); out_k.append(k)
    return np.concatenate(out_a), np.concatenate(out_k)

t0 = time.time()
grid = (np.arange(M) + 0.5) / M
a_g, k_g = scan(grid)
# rational neighbourhoods
rat = []
for q in range(1, Q + 1):
    for p in range(0, q):
        if np.gcd(p, q) == 1:
            for d in [0.0] + [s * 10.0**(-e) for e in range(2, 9) for s in (1, -1)]:
                rat.append((p / q + d) % 1.0)
rat = np.array(sorted(set(rat)))
a_r, k_r = scan(rat)
allb = np.concatenate([grid, rat]); alla = np.concatenate([a_g, a_r]); allk = np.concatenate([k_g, k_r])
absk = np.abs(allk)
imax = int(absk.argmax())
order = np.argsort(-absk)[:12]
def cf(x, n=8):
    out = []
    for _ in range(n):
        ai = int(np.floor(x)); out.append(ai); x = x - ai
        if x < 1e-12: break
        x = 1 / x
    return out
res = dict(R=R, gamma=gamma, W=W, M=M, Q=Q, g13=gamma**(-1/3), R_over_2=R / 2,
           max_abs_kstar=int(absk.max()), argmax_beta=float(allb[imax]), argmax_cf=cf(float(allb[imax])),
           max_abs_kstar_grid=int(np.abs(k_g).max()), max_abs_kstar_rat=int(np.abs(k_r).max()),
           mean_abs_kstar_grid=float(np.abs(k_g).mean()), frac_zero=float((k_g == 0).mean()),
           top=[dict(beta=float(allb[i]), kstar=int(allk[i]), a=float(alla[i]), cf=cf(float(allb[i]))) for i in order],
           hist_grid={int(k): int((np.abs(k_g) == k).sum()) for k in np.unique(np.abs(k_g))},
           seconds=time.time() - t0)
print(json.dumps({k: v for k, v in res.items() if k != 'hist_grid'}, indent=None))
json.dump(res, open(f'kstar_R{int(R)}.json', 'w'))
