"""Round 191 (preregister/round191.txt): variance of the number of primes p = a (mod q) in disjoint blocks of length H,
against (A) Var = H/(phi(q) lam^2) [ln(x/H) + 1 - gamma - ln 2pi + <ln cond chi>] and (A0) the same without the conductor
term. usage: python3 r191.py  (writes r191.json; env R191_WINDOWS to restrict, e.g. '1e9')"""
import os, json, math, time
import numpy as np
from sympy import totient, divisors, factorint
import common as C, r47

OUT = r47.OUT; PATH = os.path.join(OUT, 'r191.json')
GAMMA = 0.5772156649015329
WINDOWS = {'1e9': (10 ** 9, 11 * 10 ** 8), '1e12': (102 * 10 ** 10, 1021 * 10 ** 9)}
HS = (1000, 3000); QS = (3, 4, 5, 7)


def mu(n):
    f = factorint(n); return 0 if any(e > 1 for e in f.values()) else (-1) ** len(f)


def n_primitive(f):
    return sum(mu(f // d) * int(totient(d)) for d in divisors(f))


def mean_log_cond(q):
    """mean of ln(conductor) over the phi(q) characters mod q (a character mod q of conductor f is primitive mod f)."""
    return sum(n_primitive(f) * math.log(f) for f in divisors(q)) / int(totient(q))


def predicted(lam, H, q, with_cond=True):
    bracket = math.log(math.exp(lam) / H) + 1 - GAMMA - math.log(2 * math.pi) + (mean_log_cond(q) if with_cond else 0.0)
    return H / (int(totient(q)) * lam ** 2) * bracket


def counts(L0, L1, H, q):
    """block counts per class a (coprime to q): array (phi(q), M)."""
    cls = [a for a in range(q) if math.gcd(a, q) == 1]
    out = {a: [] for a in cls}
    for s in range(L0, L1, 10 ** 8):
        W = min(10 ** 8, L1 - s); W -= W % H
        P = np.nonzero(C.primes_mask(s, W))[0].astype(np.int64) + s
        blk = (P - s) // H
        for a in cls:
            sel = P % q == a
            out[a].append(np.bincount(blk[sel], minlength=W // H))
    return cls, {a: np.concatenate(v) for a, v in out.items()}


if __name__ == '__main__':
    t0 = time.time(); res = {}
    for wname, (L0, L1) in WINDOWS.items():
        if os.environ.get('R191_WINDOWS') and wname not in os.environ['R191_WINDOWS'].split(','):
            continue
        lam = float(np.mean(np.log(np.linspace(L0, L1, 1001)))); res[wname] = {'lambda': lam, 'L0': L0, 'L1': L1}
        for H in HS:
            for q in QS:
                cls, cnt = counts(L0, L1, H, q); A = predicted(lam, H, q, True); A0 = predicted(lam, H, q, False)
                rows = []
                for a in cls:
                    c = cnt[a].astype(np.float64); M = len(c); m = c.mean(); d = c - m; v = float((d ** 2).mean()); m4 = float((d ** 4).mean())
                    se = math.sqrt(max(m4 - v * v, 0) / M)
                    rows.append({'a': a, 'blocks': M, 'mean': m, 'var': v, 'se_var': se, 'ratio_A': v / A, 'se_ratio': se / A, 'ratio_A0': v / A0})
                rA = np.mean([r['ratio_A'] for r in rows]); rA0 = np.mean([r['ratio_A0'] for r in rows])
                se_mean = math.sqrt(sum(r['se_ratio'] ** 2 for r in rows)) / len(rows)
                res[wname]['H%d_q%d' % (H, q)] = {'H': H, 'q': q, 'A': A, 'A0': A0, 'mean_log_cond': mean_log_cond(q), 'classes': rows,
                                                   'mean_ratio_A': rA, 'mean_ratio_A0': rA0, 'se_mean_ratio': se_mean,
                                                   'z_A': (rA - 1) / se_mean, 'z_A0': (rA0 - 1) / se_mean}
                print('%s H=%d q=%d: var/A per class %s; mean %.4f (z %+.2f), mean var/A0 %.4f (z %+.2f); %d s' %
                      (wname, H, q, ' '.join('%.4f' % r['ratio_A'] for r in rows), rA, (rA - 1) / se_mean, rA0, (rA0 - 1) / se_mean, time.time() - t0), flush=True)
    if '1e12' in res:
        r = res['1e12']; res['R1_pass'] = all(abs(r['H1000_q%d' % q]['z_A']) <= 3 and r['H1000_q%d' % q]['z_A0'] > 3 for q in (3, 5, 7))
        res['R3_pass'] = bool(abs(r['H1000_q4']['z_A']) <= 3 and r['H1000_q4']['z_A0'] > 3)
        print('R1 %s  R3 %s' % (res['R1_pass'], res['R3_pass']))
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1); print('written', PATH)
