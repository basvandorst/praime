"""Round 181 (preregister/round181.txt): the second memory constant of the loops, J = I(g_{n+1}; g_{n-1} | g_n) within one
class mod q (q = 3, 7, 10, 30) and for the primes (q = 1), per class, against round 58's discrete leading-order law at the
loop's density and the derived limit J_inf - sum_{p | q odd} J_p. Estimator and law code from r58.py.
The estimator's bias is measured per class by round 69's conditional shuffle (true J = 0) and subtracted;
the registration forgot that control (added 22 Dec 08:10 UTC, before any 1e12 run and before any write-up).
usage: R181_Q=3 R181_L0=1e9 R181_L1=1.1e9 R181_OUT=r181_q3_1e9.json python3 r181.py"""
import os, json, math, time
import numpy as np
import common as C
import r58

OUT = r58.OUT
Q = int(os.environ.get('R181_Q', 3))
L0 = int(float(os.environ.get('R181_L0', 1e9))); L1 = int(float(os.environ.get('R181_L1', 1.1e9)))
PATH = os.path.join(OUT, os.environ.get('R181_OUT', 'r181_q%d_1e9.json' % Q))
CLASSES = [a for a in range(Q) if math.gcd(a, Q) == 1] if Q > 1 else [0]
PHI = len(CLASSES); STEP = 2 if Q == 1 else (Q if Q % 2 == 0 else 2 * Q)
TH = json.load(open(os.path.join(OUT, 'r58_theory.json')))
J_P = {3: TH['J_3'], 5: TH['J_5'], 7: TH['J_7']}
J_LIMIT = TH['J_inf_bits'] - sum(J_P[p] for p in J_P if Q % p == 0) / math.log(2)
r58.SH = 1 << 14; SH = r58.SH                                     # loop gaps at 1e12 exceed 2048 (q = 7, 30); 3 x 14 bits fit in int64


def law(lam_eff, step, G):
    import theory2 as T2
    ev = np.arange(step, G + 1, step)
    A, B, Cc = np.meshgrid(ev, ev, ev, indexing='ij'); A = A.ravel(); B = B.ravel(); Cc = Cc.ravel()
    m = A + B + Cc <= G; A, B, Cc = A[m], B[m], Cc[m]
    sets = np.stack([np.zeros_like(A), A, A + B, A + B + Cc], 1)
    S = np.concatenate([T2.S_many(sets[i:i + 200000]) for i in range(0, len(sets), 200000)])
    w = S * np.exp(-(A + B + Cc) / lam_eff); k = w > 0
    return r58.cmi_from_triples(((A * SH + B) * SH + Cc)[k], w[k] * 1e12)


if __name__ == '__main__':
    t0 = time.time()
    lam = float(np.mean(np.log(np.linspace(L0, L1, 1001)))); lam_eff = PHI * lam
    gaps = {a: [] for a in CLASSES}; carry = {a: np.zeros(0, np.int64) for a in CLASSES}
    for s in range(L0, L1, 10 ** 8):
        P = np.nonzero(C.primes_mask(s, min(10 ** 8, L1 - s)))[0].astype(np.int64) + s
        for a in CLASSES:
            R = np.concatenate([carry[a], P[P % Q == a] if Q > 1 else P])
            gaps[a].append(np.diff(R).astype(np.int32)); carry[a] = R[-1:]
    gaps = {a: np.concatenate(v) for a, v in gaps.items()}
    rng = np.random.default_rng(181)

    def triples_J(g1, g2, g3):
        k = (g1.astype(np.int64) * SH + g2) * SH + g3
        v, c = np.unique(k, return_counts=True)
        return r58.cmi_from_triples(v, c.astype(float)), len(c), int(c.sum())

    def control(g):
        """round 69's conditional shuffle: g3 permuted among the triples with the same g2 (keeps both pair tables; true J = 0)"""
        g1, g2, g3 = g[:-2], g[1:-1], g[2:].copy()
        order = np.argsort(g2, kind='stable'); g2s = g2[order]
        bounds = np.flatnonzero(np.diff(g2s)) + 1
        for lo, hi in zip(np.concatenate([[0], bounds]), np.concatenate([bounds, [len(order)]])):
            idx = order[lo:hi]; g3[idx] = g3[rng.permutation(idx)]
        return triples_J(g1, g2, g3)[0]
    print('q = %d: counts %d s' % (Q, time.time() - t0), flush=True)
    Jl = law(lam_eff, STEP, int(20 * lam_eff) // STEP * STEP)
    print('   discrete law %.5f bits, limit %.5f (lambda_eff %.1f, step %d)' % (Jl, J_LIMIT, lam_eff, STEP), flush=True)
    res = {'q': Q, 'classes': CLASSES, 'step': STEP, 'lambda': lam, 'lambda_eff': lam_eff, 'L0': L0, 'L1': L1, 'J_limit': J_LIMIT, 'law_discrete': Jl, 'per_class': {}}
    vals = []
    for a in CLASSES:
        g = gaps[a]; assert g.max() < SH
        Jraw, cells, ntr = triples_J(g[:-2], g[1:-1], g[2:])
        bias = float(np.mean([control(g) for _ in range(2)]))        # round 69's control, two shuffles
        J = Jraw - bias; vals.append(J)
        res['per_class'][str(a)] = {'J_raw': Jraw, 'bias_control': bias, 'J_data': J, 'triples': ntr, 'cells': cells,
                                    'data_minus_law': J - Jl, 'R1_pass': bool(abs(J - Jl) <= 0.006)}
        print('   class %2d: triples %9d cells %7d J raw %.5f, control bias %.5f, J = %.5f bits (law %+.5f) %s' %
              (a, ntr, cells, Jraw, bias, J, J - Jl, 'ok' if abs(J - Jl) <= 0.006 else 'FAIL'), flush=True)
    bound = (0.006 if Q == 30 else 0.004) if L0 < 10 ** 11 else 0.002
    res['R2_spread'] = max(vals) - min(vals); res['R2_pass'] = bool(res['R2_spread'] <= bound); res['J_mean'] = float(np.mean(vals))
    print('   R2 spread %.5f (bound %.3f) %s; mean J %.5f, mean - law %+.5f' % (res['R2_spread'], bound, 'ok' if res['R2_pass'] else 'FAIL', res['J_mean'], res['J_mean'] - Jl))
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1); print('written', PATH, '%d s' % res['seconds'])
