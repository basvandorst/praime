"""Round 177 (preregister/round177.txt): the loop's own gap law. For each last digit a, the distance D between consecutive
primes ending in a (the other loops skipped), D <= DMAX, against two frozen predictions: H0 the crude Gallagher-type law
S({0,D}) exp(-D/(4 lambda)) and H1 round 47's conditioned expansion with the interior restricted to the loop (points
10, 20, ..., D - 10), classes mod 30030 averaged exactly, y = 13, order 2; plus the model-free homogeneity test of the
four loops. usage: R177_L0=1e9 R177_L1=1.1e9 R177_DMAX=600 R177_OUT=r177_1e9.json python3 r177.py"""
import os, json, math, time
from itertools import combinations
import numpy as np
import common as C
import r47

assert r47.Y == 13
OUT = r47.OUT
PP = r47.PP
L0 = int(float(os.environ.get('R177_L0', 1e9))); L1 = int(float(os.environ.get('R177_L1', 1.1e9)))
LAM = math.log((L0 + L1) / 2); RHO0 = 1 / (LAM * r47.RHO_DEN)
DMAX = int(os.environ.get('R177_DMAX', 600))
DIG = (1, 3, 7, 9)
DS = np.arange(10, DMAX + 1, 10)
PATH = os.path.join(OUT, os.environ.get('R177_OUT', 'r177_1e9.json'))
CLS_ALL = np.array([a for a in range(PP) if math.gcd(a, PP) == 1], dtype=np.int64)


def setup_loop(h):
    """r47.setup with the interior restricted to the points 10, 20, ..., h - 10 (the same loop)."""
    pts = np.arange(10, h, 10, dtype=np.int64); n = len(pts)
    S2 = float(r47.S_gt(np.array([[0, h]]))[0])
    s1 = r47.S_gt(np.stack([np.zeros(n, np.int64), np.full(n, h), pts], 1)) / S2 if n else np.zeros(0)
    R = np.zeros((n, n))
    if n > 1:
        ij = np.array(list(combinations(range(n), 2)), dtype=np.int64)
        s2 = r47.S_gt(np.stack([np.zeros(len(ij), np.int64), np.full(len(ij), h), pts[ij[:, 0]], pts[ij[:, 1]]], 1)) / S2
        rij = s2 / (s1[ij[:, 0]] * s1[ij[:, 1]]) - 1
        R[ij[:, 0], ij[:, 1]] = rij; R[ij[:, 1], ij[:, 0]] = rij
    cls = CLS_ALL[np.gcd(CLS_ALL + h, PP) == 1]
    M = (np.gcd(cls[:, None] + pts[None, :], PP) == 1).astype(np.float64) if n else np.zeros((len(cls), 0))
    return {'h': h, 'S2': S2, 's1': s1, 'R': R, 'M': M, 'cls': cls}


def law_tables():
    """H1[a_index, D_index] (conditioned expansion restricted to the loop) and H0[D_index] (crude law)."""
    H1 = np.zeros((4, len(DS))); H0 = np.zeros(len(DS))
    for j, D in enumerate(DS):
        st = setup_loop(int(D)); M = st['M']; p = RHO0 * st['s1']
        logPi = M @ np.log1p(-p) if M.shape[1] else np.zeros(M.shape[0])
        if M.shape[1] > 1:
            w = p / (1 - p)
            logPi += 0.5 * np.sum((M @ ((w[:, None] * w[None, :]) * st['R'])) * M, axis=1)
        np.add.at(H1[:, j], np.searchsorted(DIG, st['cls'] % 10), RHO0 * st['S2'] * np.exp(logPi))
        H0[j] = st['S2'] * math.exp(-D / (4 * LAM))                 # S_{>13} part of S({0,D}); the factor for q <= 13
    # the small-prime part of S({0, D}) for the crude law: product over q <= 13 of (1 - nu_q/q)/(1 - 1/q)^2, nu_q = 1 if q | D else 2
    for j, D in enumerate(DS):
        for q in r47.SMALL:
            nu = 1 if D % q == 0 else 2
            H0[j] *= (1 - nu / q) / (1 - 1 / q) ** 2
    return H1, H0


def count_table():
    """N[a_index, D_index]: number of consecutive primes of the loop a at distance D."""
    N = np.zeros((4, len(DS))); last = {a: None for a in DIG}
    for s0 in range(L0, L1, 10 ** 8):
        P = np.nonzero(C.primes_mask(s0, min(10 ** 8, L1 - s0)))[0].astype(np.int64) + s0
        for i, a in enumerate(DIG):
            Q = P[P % 10 == a]
            if last[a] is not None:
                Q = np.concatenate([[last[a]], Q])
            d = np.diff(Q); ok = d <= DMAX
            np.add.at(N[i], (d[ok] - 10) // 10, 1)
            last[a] = int(Q[-1])
    return N


def loop_stats(N, pred, name):
    out = {}; zmax = 0.0; chi_tot = 0.0; df_tot = 0
    for i, a in enumerate(DIG):
        n = N[i]; tot = n.sum(); q = pred[i] / pred[i].sum(); e = tot * q
        chi2 = float(np.sum((n - e) ** 2 / e)); df = len(n) - 1
        z = (n / tot - q) / np.sqrt(q * (1 - q) / tot)
        zmax = max(zmax, float(np.max(np.abs(z)))); chi_tot += chi2; df_tot += df
        out[str(a)] = {'n': int(tot), 'chi2': chi2, 'df': df, 'max_abs_z': float(np.max(np.abs(z))),
                       'data': (n / tot).tolist(), 'pred': q.tolist(), 'z': z.tolist(),
                       'pass': bool(abs(chi2 - df) <= 3 * math.sqrt(2 * df) and np.max(np.abs(z)) < 4)}
        print('   %s loop %d: n=%9d chi2 %7.1f/%d max|z| %.2f %s' % (name, a, tot, chi2, df, out[str(a)]['max_abs_z'], 'ok' if out[str(a)]['pass'] else 'FAIL'))
    return {'loops': out, 'chi2_total': chi_tot, 'df_total': df_tot, 'max_abs_z': zmax, 'loops_passing': sum(v['pass'] for v in out.values())}


def homogeneity(N):
    """Pearson chi2 of the 4 x cells contingency table (same gap shape in every loop?)."""
    E = np.outer(N.sum(1), N.sum(0)) / N.sum()
    chi2 = float(np.sum((N - E) ** 2 / E)); df = 3 * (N.shape[1] - 1)
    return {'chi2': chi2, 'df': df, 'sigma': (chi2 - df) / math.sqrt(2 * df), 'pass': bool(abs(chi2 - df) <= 3 * math.sqrt(2 * df))}


if __name__ == '__main__':
    t0 = time.time()
    H1, H0 = law_tables(); print('law tables %d s; H1 identical across loops: max rel diff %.1e' %
                                 (time.time() - t0, float(np.max(np.abs(H1 / H1.sum(1, keepdims=True) - H1[0] / H1[0].sum())))), flush=True)
    N = count_table(); print('counts %d s, loop gaps %d' % (time.time() - t0, int(N.sum())), flush=True)
    res = {'lambda': LAM, 'L0': L0, 'L1': L1, 'DMAX': DMAX, 'digits': DIG, 'D': DS.tolist(), 'counts': N.tolist(),
           'H1': H1.tolist(), 'H0': H0.tolist()}
    res['R1_H1'] = loop_stats(N, H1, 'H1 conditioned')
    res['R2_homogeneity'] = homogeneity(N)
    print('   R2 homogeneity of the four loops: chi2 %.1f on %d df (%+.1f sigma) %s' %
          (res['R2_homogeneity']['chi2'], res['R2_homogeneity']['df'], res['R2_homogeneity']['sigma'], 'ok' if res['R2_homogeneity']['pass'] else 'FAIL'))
    res['R3_H0'] = loop_stats(N, np.tile(H0, (4, 1)), 'H0 crude')
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1)
    print('written', PATH, '%d s' % res['seconds'])
