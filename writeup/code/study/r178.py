"""Round 178 (preregister/round178.txt): the memory of a loop. Mutual information of consecutive gaps within one
last-digit loop (plug-in with Miller-Madow correction, no truncation), per loop, against the discrete leading-order law
at the loop's density and the derived limit I_inf - I_5 = 0.25555 bits; the primes' own I in the same window for
comparison. usage: R178_L0=1e9 R178_L1=1.1e9 R178_OUT=r178_1e9.json python3 r178.py"""
import os, json, math, time
import numpy as np
import common as C
import theory2 as T2

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study')
L0 = int(float(os.environ.get('R178_L0', 1e9))); L1 = int(float(os.environ.get('R178_L1', 1.1e9)))
PATH = os.path.join(OUT, os.environ.get('R178_OUT', 'r178_1e9.json'))
DIG = (1, 3, 7, 9); SH = 1 << 20
I_INF = 0.26965                                                      # round 56, bits


def I_q(q):
    fA = (1 - 2 / q) / (1 - 1 / q) ** 3; fB = (1 - 3 / q) / (1 - 1 / q) ** 3
    t = (q - 1) / q ** 2 * fA * math.log((1 - 1 / q) / (1 - 2 / q))
    if fB > 0:                                                       # q = 3: f_B = 0 and 0 ln 0 = 0
        t += (q - 1) * (q - 2) / q ** 2 * fB * math.log((1 - 3 / q) * (1 - 1 / q) / (1 - 2 / q) ** 2)
    return t


I_5 = I_q(5) / math.log(2); I_LOOP_INF = I_INF - I_5


def mi_counts(keys, w):
    """plug-in mutual information (bits) of the pairs keys = g1 * SH + g2 with weights w"""
    Hm = lambda c: float(-np.sum((c / c.sum()) * np.log2(c / c.sum())))
    def marg(k):
        u, inv = np.unique(k, return_inverse=True); return np.bincount(inv, weights=w)
    return Hm(marg(keys // SH)) + Hm(marg(keys % SH)) - Hm(w)


def mi_data(acc):
    keys = np.array(list(acc.keys()), np.int64); cnt = np.array(list(acc.values()), float); N = cnt.sum()
    I = mi_counts(keys, cnt)
    nz1 = len(np.unique(keys // SH)); nz2 = len(np.unique(keys % SH)); cells = len(cnt)
    I += ((nz1 - 1) + (nz2 - 1) - (cells - 1)) / (2 * N * math.log(2))  # Miller-Madow
    return I, int(N), cells


def law_discrete(lam_eff, step, G):
    """discrete leading-order law: weights S({0, a, a + b}) exp(-(a + b)/lam_eff) on the grid of multiples of step"""
    ev = np.arange(step, G + 1, step)
    A, B = np.meshgrid(ev, ev, indexing='ij'); A = A.ravel(); B = B.ravel(); m = A + B <= G; A, B = A[m], B[m]
    sets = np.stack([np.zeros_like(A), A, A + B], 1)
    S = np.concatenate([T2.S_many(sets[i:i + 200000]) for i in range(0, len(sets), 200000)])
    w = S * np.exp(-(A + B) / lam_eff); k = w > 0
    return mi_counts((A * SH + B)[k], w[k])


def add_pairs(acc, g):
    k = g[:-1] * SH + g[1:]
    v, c = np.unique(k, return_counts=True)
    for a, b in zip(v.tolist(), c.tolist()):
        acc[a] = acc.get(a, 0) + b


if __name__ == '__main__':
    t0 = time.time()
    lam = float(np.mean(np.log(np.linspace(L0, L1, 1001))))
    acc = {a: {} for a in DIG}; acc_all = {}; carry = {a: np.zeros(0, np.int64) for a in DIG}; carry_all = np.zeros(0, np.int64)
    for s in range(L0, L1, 10 ** 8):
        P = np.nonzero(C.primes_mask(s, min(10 ** 8, L1 - s)))[0].astype(np.int64) + s
        Q = np.concatenate([carry_all, P]); add_pairs(acc_all, np.diff(Q)); carry_all = P[-2:]
        for a in DIG:
            Q = np.concatenate([carry[a], P[P % 10 == a]]); add_pairs(acc[a], np.diff(Q)); carry[a] = Q[-2:]
    print('counts %d s' % (time.time() - t0), flush=True)
    res = {'lambda': lam, 'L0': L0, 'L1': L1, 'I_inf': I_INF, 'I_5': I_5, 'I_loop_inf': I_LOOP_INF, 'loops': {}}
    Ip, Np, cp = mi_data(acc_all)
    res['primes'] = {'I_data': Ip, 'pairs': Np, 'cells': cp, 'lambda_times_excess': lam * (Ip - I_INF)}
    res['law_loop_discrete'] = law_discrete(4 * lam, 10, int(120 * lam) // 10 * 10)
    res['law_primes_discrete'] = law_discrete(lam, 2, int(30 * lam) // 2 * 2)
    print('law %d s: loop discrete %.5f (limit %.5f), primes discrete %.5f (limit %.5f)' %
          (time.time() - t0, res['law_loop_discrete'], I_LOOP_INF, res['law_primes_discrete'], I_INF), flush=True)
    vals = []
    for a in DIG:
        I, N, cells = mi_data(acc[a]); vals.append(I)
        res['loops'][str(a)] = {'I_data': I, 'pairs': N, 'cells': cells, 'data_minus_law': I - res['law_loop_discrete'],
                                'R1_pass': bool(abs(I - res['law_loop_discrete']) <= 0.006),
                                'four_lambda_times_excess': 4 * lam * (I - I_LOOP_INF)}
        print('   loop %d: pairs %9d cells %6d I = %.5f bits, law %.5f (diff %+.5f) %s, 4 lambda (I - I_loop,inf) = %.3f' %
              (a, N, cells, I, res['law_loop_discrete'], I - res['law_loop_discrete'], 'ok' if res['loops'][str(a)]['R1_pass'] else 'FAIL', 4 * lam * (I - I_LOOP_INF)))
    res['R2_spread'] = max(vals) - min(vals); res['R2_pass'] = bool(res['R2_spread'] <= (0.004 if L0 < 10 ** 11 else 0.002))
    res['R3_pass'] = bool(max(vals) < Ip)
    print('   primes: pairs %d I = %.5f bits (law %.5f, limit %.5f), lambda (I - I_inf) = %.3f' % (Np, Ip, res['law_primes_discrete'], I_INF, lam * (Ip - I_INF)))
    print('   R2 spread of the four loops %.5f bits %s; R3 loops below primes %s' % (res['R2_spread'], 'ok' if res['R2_pass'] else 'FAIL', 'ok' if res['R3_pass'] else 'FAIL'))
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1)
    print('written', PATH, '%d s' % res['seconds'])
