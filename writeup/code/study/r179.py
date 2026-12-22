"""Round 179 (preregister/round179.txt): the memory ladder of the loops. For a modulus q, the primes in one class a mod q
as a sequence of their own; mutual information of consecutive loop gaps per class (plug-in, Miller-Madow, no
truncation) against the discrete leading-order law at the loop's density and the derived limit
I_inf - sum_{p | q odd} I_p. usage: R179_Q=3 R179_L0=1e9 R179_L1=1.1e9 R179_OUT=r179_q3_1e9.json python3 r179.py"""
import os, json, math, time
import numpy as np
import common as C
import r178

Q = int(os.environ.get('R179_Q', 3))
L0 = int(float(os.environ.get('R179_L0', 1e9))); L1 = int(float(os.environ.get('R179_L1', 1.1e9)))
PATH = os.path.join(r178.OUT, os.environ.get('R179_OUT', 'r179_q%d_1e9.json' % Q))
CLASSES = [a for a in range(Q) if math.gcd(a, Q) == 1]
PHI = len(CLASSES); STEP = Q if Q % 2 == 0 else 2 * Q
ODD = [p for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31) if Q % p == 0]
I_LIMIT = r178.I_INF - sum(r178.I_q(p) for p in ODD) / math.log(2)

if __name__ == '__main__':
    t0 = time.time()
    lam = float(np.mean(np.log(np.linspace(L0, L1, 1001))))
    acc = {a: {} for a in CLASSES}; carry = {a: np.zeros(0, np.int64) for a in CLASSES}
    for s in range(L0, L1, 10 ** 8):
        P = np.nonzero(C.primes_mask(s, min(10 ** 8, L1 - s)))[0].astype(np.int64) + s
        for a in CLASSES:
            R = np.concatenate([carry[a], P[P % Q == a]]); r178.add_pairs(acc[a], np.diff(R)); carry[a] = R[-2:]
    print('q = %d: counts %d s' % (Q, time.time() - t0), flush=True)
    lam_eff = PHI * lam
    law = r178.law_discrete(lam_eff, STEP, int(30 * lam_eff) // STEP * STEP)
    print('   discrete law %.5f bits, limit %.5f (lambda_eff %.1f, step %d, lambda_eff/step %.1f)' % (law, I_LIMIT, lam_eff, STEP, lam_eff / STEP), flush=True)
    res = {'q': Q, 'classes': CLASSES, 'step': STEP, 'lambda': lam, 'lambda_eff': lam_eff, 'L0': L0, 'L1': L1,
           'I_limit': I_LIMIT, 'law_discrete': law, 'per_class': {}}
    vals = []
    for a in CLASSES:
        I, N, cells = r178.mi_data(acc[a]); vals.append(I)
        res['per_class'][str(a)] = {'I_data': I, 'pairs': N, 'cells': cells, 'data_minus_law': I - law, 'R1_pass': bool(abs(I - law) <= 0.006)}
        print('   class %2d: pairs %9d cells %6d I = %.5f bits (law %+.5f) %s' % (a, N, cells, I, I - law, 'ok' if abs(I - law) <= 0.006 else 'FAIL'))
    bound = (0.006 if Q == 30 else 0.004) if L0 < 10 ** 11 else 0.002
    res['R2_spread'] = max(vals) - min(vals); res['R2_pass'] = bool(res['R2_spread'] <= bound); res['I_mean'] = float(np.mean(vals))
    print('   R2 spread %.5f bits (bound %.3f) %s; mean I %.5f, mean - law %+.5f, lambda_eff (mean - limit) %.3f' %
          (res['R2_spread'], bound, 'ok' if res['R2_pass'] else 'FAIL', res['I_mean'], res['I_mean'] - law, lam_eff * (res['I_mean'] - I_LIMIT)))
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1)
    print('written', PATH, '%d s' % res['seconds'])
