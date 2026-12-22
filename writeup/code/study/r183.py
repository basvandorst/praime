"""Round 183 (preregister/round183.txt): the k-th neighbour per last-digit pair, cell by cell, k = 2, 3:
P(p_{n+k} - p_n = D | digits a -> b, D <= DMAX) against round 81's generating-function law per class (r85.py's T[k]
before the sum over D) and the pair-blind null. usage: R183_L0=1e9 R183_L1=1.1e9 R183_DMAX=240 R183_OUT=r183_1e9.json python3 r183.py"""
import os, json, math, time
import numpy as np
import common as C
import r47

assert r47.Y == 13
OUT = r47.OUT; PP = r47.PP
CLS = np.array([a for a in range(PP) if math.gcd(a, PP) == 1], dtype=np.int64)
L0 = int(float(os.environ.get('R183_L0', 1e9))); L1 = int(float(os.environ.get('R183_L1', 1.1e9)))
LAM = math.log((L0 + L1) / 2); RHO0 = 1 / (LAM * r47.RHO_DEN)
DMAX = int(os.environ.get('R183_DMAX', 240)); NZ = 48; KS = (2, 3)
DIG = (1, 3, 7, 9); DS = np.arange(2, DMAX + 1, 2)
Z = np.exp(2j * np.pi * np.arange(NZ) / NZ)
PATH = os.path.join(OUT, os.environ.get('R183_OUT', 'r183_1e9.json'))


def law_tables():
    """L[k][a_index, D_index]: law weight that the k-th prime after a prime of last digit a is at distance D (r85.py's code)."""
    L = {k: np.zeros((4, len(DS))) for k in KS}
    for j, D in enumerate(DS):
        st = r47.setup(int(D)); M = st['M']; n = M.shape[1]; p = RHO0 * st['s1']
        cls = CLS[np.gcd(CLS + D, PP) == 1]
        logG = np.zeros((M.shape[0], NZ), complex)
        if n:
            logG += M @ np.log1p(p[:, None] * (Z[None, :] - 1))
        if n > 1:
            W = p[:, None] * (Z[None, :] - 1) / (1 + p[:, None] * (Z[None, :] - 1))
            for m in range(NZ):
                X = M * W[:, m][None, :]
                logG[:, m] += 0.5 * np.sum((X.real @ st['R'] + 1j * (X.imag @ st['R'])) * X, axis=1)
        coef = np.fft.fft(np.exp(logG), axis=1).real / NZ
        da = np.searchsorted(DIG, cls % 10)
        for k in KS:
            np.add.at(L[k][:, j], da, RHO0 * st['S2'] * coef[:, k - 1])
    return L


def count_tables():
    N = {k: np.zeros((4, len(DS))) for k in KS}; carry = np.zeros(0, np.int64)
    for s0 in range(L0, L1, 10 ** 8):
        P = np.concatenate([carry, np.nonzero(C.primes_mask(s0, min(10 ** 8, L1 - s0)))[0].astype(np.int64) + s0])
        for k in KS:
            a = P[:-k]; d = P[k:] - P[:-k]
            if len(carry):
                a = a[max(0, len(carry) - k):]; d = d[max(0, len(carry) - k):]
            ok = d <= DMAX
            np.add.at(N[k], (np.searchsorted(DIG, a[ok] % 10), (d[ok] - 2) // 2), 1)
        carry = P[-max(KS):]
    return N


def pair_stats(N, pred, name):
    out = {}; zmax = 0.0; chi_tot = 0.0; df_tot = 0
    for i, a in enumerate(DIG):
        for b in DIG:
            sel = (a + DS) % 10 == b
            n = N[i, sel]; tot = n.sum(); q = pred[i, sel]; q = q / q.sum(); e = tot * q
            # merge cells with expected count below 5 into the next cell (registered)
            nm, em = [], []; cn = ce = 0.0
            for x, y in zip(n, e):
                cn += x; ce += y
                if ce >= 5:
                    nm.append(cn); em.append(ce); cn = ce = 0.0
            if ce > 0:
                if em:
                    nm[-1] += cn; em[-1] += ce
                else:
                    nm.append(cn); em.append(ce)
            nm = np.array(nm); em = np.array(em)
            chi2 = float(np.sum((nm - em) ** 2 / em)); df = len(nm) - 1
            qm = em / tot; z = (nm / tot - qm) / np.sqrt(qm * (1 - qm) / tot)
            zmax = max(zmax, float(np.max(np.abs(z)))); chi_tot += chi2; df_tot += df
            out['%d->%d' % (a, b)] = {'n': int(tot), 'chi2': chi2, 'df': df, 'max_abs_z': float(np.max(np.abs(z))),
                                      'pass': bool(abs(chi2 - df) <= 3 * math.sqrt(2 * df) and np.max(np.abs(z)) < 4)}
    npass = sum(v['pass'] for v in out.values())
    print('%s: total chi2 %.1f on %d df (%+.1f sigma), max |z| %.2f, pairs passing %d/16' % (name, chi_tot, df_tot, (chi_tot - df_tot) / math.sqrt(2 * df_tot), zmax, npass))
    return {'pairs': out, 'chi2_total': chi_tot, 'df_total': df_tot, 'max_abs_z': zmax, 'pairs_passing': npass}


if __name__ == '__main__':
    t0 = time.time()
    L = law_tables(); print('law %d s' % (time.time() - t0), flush=True)
    N = count_tables(); print('counts %d s' % (time.time() - t0), flush=True)
    res = {'lambda': LAM, 'L0': L0, 'L1': L1, 'DMAX': DMAX, 'k': {}}
    for k in KS:
        print('k = %d, pairs counted %d' % (k, int(N[k].sum())))
        H0 = np.tile(N[k].sum(0, keepdims=True), (4, 1))
        res['k'][str(k)] = {'counts': N[k].tolist(), 'law': L[k].tolist(),
                            'H1': pair_stats(N[k], L[k], '  H1 k-th neighbour law'), 'H0': pair_stats(N[k], H0, '  H0 pair-blind')}
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1); print('written', PATH)
