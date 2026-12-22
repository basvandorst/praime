"""Round 182 (preregister/round182.txt): the entropy of the loop's next gap, per class of q = 3, 7, 10, 30 and the primes
(q = 1), against the discrete leading-order law on the loop's grid and the derived asymptote log2(e lambda) - K_q / ln 2,
K_q = K + sum_{p | q odd} ((p-2)/(p-1)) ln((p-1)/(p-2)). usage: R182_Q=3 R182_L0=1e9 R182_L1=1.1e9 R182_OUT=... python3 r182.py"""
import os, json, math, time
import numpy as np
import common as C
import theory2 as T2

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study')
Q = int(os.environ.get('R182_Q', 3))
L0 = int(float(os.environ.get('R182_L0', 1e9))); L1 = int(float(os.environ.get('R182_L1', 1.1e9)))
PATH = os.path.join(OUT, os.environ.get('R182_OUT', 'r182_q%d_1e9.json' % Q))
CLASSES = [a for a in range(Q) if math.gcd(a, Q) == 1] if Q > 1 else [0]
PHI = len(CLASSES); STEP = 2 if Q == 1 else (Q if Q % 2 == 0 else 2 * Q)
K = json.load(open(os.path.join(OUT, 'r52.json')))['K'] if os.path.exists(os.path.join(OUT, 'r52.json')) and 'K' in json.load(open(os.path.join(OUT, 'r52.json'))) else 0.7627474
K_Q = K + sum((p - 2) / (p - 1) * math.log((p - 1) / (p - 2)) for p in (3, 5, 7) if Q % p == 0)


def H_mm(counts):
    c = np.asarray(counts, float); n = c.sum(); p = c / n
    return float(-np.sum(p * np.log2(p)) + (len(c) - 1) / (2 * n * math.log(2)))


def law_discrete(lam, step, G):
    D = np.arange(step, G + 1, step)
    S = T2.S_many(np.stack([np.zeros_like(D), D], 1)); w = S * np.exp(-D / (PHI * lam)); w = w[w > 0]; p = w / w.sum()
    return float(-np.sum(p * np.log2(p)))


if __name__ == '__main__':
    t0 = time.time()
    lam = float(np.mean(np.log(np.linspace(L0, L1, 1001))))
    cnt = {a: {} for a in CLASSES}; carry = {a: np.zeros(0, np.int64) for a in CLASSES}
    for s in range(L0, L1, 10 ** 8):
        P = np.nonzero(C.primes_mask(s, min(10 ** 8, L1 - s)))[0].astype(np.int64) + s
        for a in CLASSES:
            R = np.concatenate([carry[a], P[P % Q == a] if Q > 1 else P]); v, c = np.unique(np.diff(R), return_counts=True)
            for x, y in zip(v.tolist(), c.tolist()):
                cnt[a][x] = cnt[a].get(x, 0) + y
            carry[a] = R[-1:]
    Hl = law_discrete(lam, STEP, int(30 * PHI * lam) // STEP * STEP)
    Hasym = math.log2(math.e * lam) - K_Q / math.log(2)
    res = {'q': Q, 'classes': CLASSES, 'step': STEP, 'lambda': lam, 'L0': L0, 'L1': L1, 'K': K, 'K_q': K_Q, 'H_asymptote': Hasym, 'H_law_discrete': Hl, 'per_class': {}}
    print('q = %d: lambda %.4f, K_q %.6f, asymptote %.5f bits, discrete law %.5f bits (%d s)' % (Q, lam, K_Q, Hasym, Hl, time.time() - t0))
    vals = []
    for a in CLASSES:
        c = np.array(list(cnt[a].values()), float); H = H_mm(c); vals.append(H)
        res['per_class'][str(a)] = {'H_data': H, 'gaps': int(c.sum()), 'cells': len(c), 'data_minus_law': H - Hl, 'data_minus_asymptote': H - Hasym, 'R1_pass': bool(abs(H - Hl) <= 0.010)}
        print('   class %2d: gaps %9d cells %4d H = %.5f bits (law %+.5f, asymptote %+.5f) %s' % (a, c.sum(), len(c), H, H - Hl, H - Hasym, 'ok' if abs(H - Hl) <= 0.010 else 'FAIL'))
    bound = 0.004 if L0 < 10 ** 11 else 0.002
    res['R2_spread'] = max(vals) - min(vals); res['R2_pass'] = bool(res['R2_spread'] <= bound); res['H_mean'] = float(np.mean(vals))
    print('   R2 spread %.5f (bound %.3f) %s; mean H %.5f, lambda (mean - asymptote) %.3f' % (res['R2_spread'], bound, 'ok' if res['R2_pass'] else 'FAIL', res['H_mean'], lam * (res['H_mean'] - Hasym)))
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1); print('written', PATH)
