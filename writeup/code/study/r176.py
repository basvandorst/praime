"""Round 176 (preregister/round176.txt): the conditional gap distribution per last-digit pair,
P(p_{n+1} - p_n = D | p_n ends in a, p_{n+1} ends in b), D <= DMAX, against two frozen predictions:
H0 pair-blind (the overall gap counts restricted to D = b - a mod 10) and H1 round 47's conditioned Hardy-Littlewood
expansion per class (y = 13, order 2, lambda = ln of the window middle, nothing fitted).
usage: R176_L0=1e9 R176_L1=1.1e9 R176_DMAX=240 R176_OUT=r176_1e9.json python3 r176.py"""
import os, json, math, time
import numpy as np
import common as C
import r47

assert r47.Y == 13
OUT = r47.OUT
PP = r47.PP
L0 = int(float(os.environ.get('R176_L0', 1e9))); L1 = int(float(os.environ.get('R176_L1', 1.1e9)))
LAM = math.log((L0 + L1) / 2); RHO0 = 1 / (LAM * r47.RHO_DEN)
DMAX = int(os.environ.get('R176_DMAX', 240))
DIG = (1, 3, 7, 9)
DS = np.arange(2, DMAX + 1, 2)
PATH = os.path.join(OUT, os.environ.get('R176_OUT', 'r176_1e9.json'))


def law_table():
    """L[a_index, D_index]: law weight that a prime of last digit a is followed by the gap D (k = 1 of round 81's law,
    i.e. round 47's share per class before the average over classes)."""
    L = np.zeros((4, len(DS)))
    for j, D in enumerate(DS):
        st = r47.setup(int(D)); M = st['M']; p = RHO0 * st['s1']
        cls = np.array([a for a in range(PP) if math.gcd(a, PP) == 1], dtype=np.int64)
        cls = cls[np.gcd(cls + D, PP) == 1]                        # rows of M, in setup's order
        logPi = M @ np.log1p(-p)
        if M.shape[1] > 1:
            w = p / (1 - p)
            logPi += 0.5 * np.sum((M @ ((w[:, None] * w[None, :]) * st['R'])) * M, axis=1)
        wgt = RHO0 * st['S2'] * np.exp(logPi)
        np.add.at(L[:, j], np.searchsorted(DIG, cls % 10), wgt)
    return L


def count_table():
    """N[a_index, D_index]: number of consecutive prime pairs in the window with p_n ending in a and gap D."""
    N = np.zeros((4, len(DS))); carry = np.zeros(0, np.int64)
    for s0 in range(L0, L1, 10 ** 8):
        P = np.concatenate([carry, np.nonzero(C.primes_mask(s0, min(10 ** 8, L1 - s0)))[0].astype(np.int64) + s0])
        a = P[:-1]; d = np.diff(P)
        if len(carry):
            a = a[len(carry) - 1:]; d = d[len(carry) - 1:]
        ok = d <= DMAX
        np.add.at(N, (np.searchsorted(DIG, a[ok] % 10), (d[ok] - 2) // 2), 1)
        carry = P[-1:]
    return N


def pair_stats(N, pred_shape, name):
    """Per pair (a, b): multinomial chi2 of the counts N restricted to D = b - a mod 10 against the predicted shape."""
    out = {}; zmax = 0.0; chi_tot = 0.0; df_tot = 0
    for i, a in enumerate(DIG):
        for b in DIG:
            sel = (a + DS) % 10 == b
            n = N[i, sel]; tot = n.sum()
            q = pred_shape[i, sel]; q = q / q.sum()
            e = tot * q
            live = e > 0                                           # H0 has empty cells where no gap D occurred at all
            chi2 = float(np.sum((n[live] - e[live]) ** 2 / e[live])); df = int(live.sum() - 1)
            z = np.zeros(len(n)); z[live] = (n[live] / tot - q[live]) / np.sqrt(q[live] * (1 - q[live]) / tot)
            zmax = max(zmax, float(np.max(np.abs(z)))); chi_tot += chi2; df_tot += df
            out['%d->%d' % (a, b)] = {'n': int(tot), 'chi2': chi2, 'df': df, 'max_abs_z': float(np.max(np.abs(z))),
                                      'D': DS[sel].tolist(), 'data': (n / tot).tolist(), 'pred': q.tolist(),
                                      'pass': bool(abs(chi2 - df) <= 3 * math.sqrt(2 * df) and np.max(np.abs(z)) < 4)}
    npass = sum(v['pass'] for v in out.values())
    print('%s: total chi2 %.1f on %d df (%.1f sigma), max |z| %.2f, pairs passing %d/16' %
          (name, chi_tot, df_tot, (chi_tot - df_tot) / math.sqrt(2 * df_tot), zmax, npass))
    for k, v in out.items():
        print('   %s n=%8d chi2 %6.1f/%d  max|z| %.2f %s' % (k, v['n'], v['chi2'], v['df'], v['max_abs_z'], 'ok' if v['pass'] else 'FAIL'))
    return {'pairs': out, 'chi2_total': chi_tot, 'df_total': df_tot, 'max_abs_z': zmax, 'pairs_passing': npass}


if __name__ == '__main__':
    t0 = time.time()
    L = law_table(); print('law table %d s' % (time.time() - t0), flush=True)
    N = count_table(); print('counts %d s, pairs %d' % (time.time() - t0, int(N.sum())), flush=True)
    H0 = np.tile(N.sum(0, keepdims=True), (4, 1))                  # pair-blind: overall gap counts
    res = {'lambda': LAM, 'L0': L0, 'L1': L1, 'DMAX': DMAX, 'digits': DIG, 'D': DS.tolist(),
           'counts': N.tolist(), 'law': L.tolist(),
           'H1_hardy_littlewood': pair_stats(N, L, 'H1 Hardy-Littlewood per class'),
           'H0_pair_blind': pair_stats(N, H0, 'H0 pair-blind')}
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1)
    print('written', PATH, '%d s' % res['seconds'])
