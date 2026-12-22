"""Round 186: is the cubic character of 10 (a non-abelian Chebotarev label) independent of the prime's position?
usage: R186_L0=1e9 R186_L1=1.1e9 R186_OUT=r186_1e9.json python3 r186.py"""
import os, json, math, time
import numpy as np, gmpy2
import common as C

L0 = int(float(os.environ.get('R186_L0', 1e9))); L1 = int(float(os.environ.get('R186_L1', 1.1e9)))
OUT = os.path.join(os.path.dirname(__file__), '..', '..', 'data', 'study', os.environ.get('R186_OUT', 'r186_1e9.json'))
rng = np.random.default_rng(186)

def readings(name, lab, sel):
    """sel: which primes carry the label (1 mod 3 for the cubic ones, all for the quadratic); lab boolean on all primes"""
    r = {}; p1 = lab[sel].mean(); r['density'] = p1; r['n_labelled'] = int(sel.sum())
    # P1: consecutive primes both in sel
    both = sel[:-1] & sel[1:]; a = lab[:-1][both]; b = lab[1:][both]; n = int(both.sum())
    k = int((a & b).sum()); e = n * p1 * p1; z = (k - e) / math.sqrt(e * (1 - p1 * p1))
    r['P1'] = {'pairs': n, 'both_labelled': k, 'expected': e, 'z': z, 'pass': abs(z) < 3}
    # P2: mean gap after a labelled vs unlabelled prime
    g = np.diff(P)[sel[:-1]]; l = lab[:-1][sel[:-1]]
    m1, m0 = g[l].mean(), g[~l].mean(); se = math.sqrt(g[l].var() / l.sum() + g[~l].var() / (~l).sum()); z2 = (m1 - m0) / se
    r['P2'] = {'mean_gap_after_1': m1, 'mean_gap_after_0': m0, 'z': z2, 'pass': abs(z2) < 3}
    # P3: gap law of the labelled set vs 20 Bernoulli(p1) thinnings of sel
    Q = P[sel]; cell = 6; G = int(12 * lam / p1) // cell * cell
    def hist(mask): return np.bincount(np.minimum(np.diff(Q[mask]) // cell, G // cell), minlength=G // cell + 1)[:-1].astype(float)
    hA = hist(lab[sel]); thin = [hist(rng.random(len(Q)) < p1) for _ in range(20)]; mean = np.mean(thin, 0)
    keep = mean >= 5
    def chi(h): return float(np.sum((h[keep] / h.sum() * mean.sum() - mean[keep]) ** 2 / mean[keep]))
    cA = chi(hA); ct = sorted(chi(h) for h in thin)
    r['P3'] = {'chi2_A': cA, 'df': int(keep.sum()), 'thinning_chi2_min': ct[0], 'thinning_chi2_max': ct[-1], 'pass': cA <= ct[-1]}
    print('%s: density %.5f; P1 z %+.2f (%d pairs); P2 gaps %.4f vs %.4f z %+.2f; P3 chi2 %.1f on %d, thinnings %.1f..%.1f'
          % (name, p1, z, n, m1, m0, z2, cA, keep.sum(), ct[0], ct[-1]), flush=True)
    return r

if __name__ == '__main__':
    t = time.time(); P = []
    for s in range(L0, L1, 10 ** 8):
        P.append(np.nonzero(C.primes_mask(s, min(10 ** 8, L1 - s)))[0].astype(np.int64) + s)
    P = np.concatenate(P); lam = math.log((L0 + L1) / 2)
    one = P % 3 == 1
    def cubic(base):
        out = np.zeros(len(P), bool); idx = np.nonzero(one)[0]
        for i in idx: p = int(P[i]); out[i] = gmpy2.powmod(base, (p - 1) // 3, p) == 1
        return out
    def quadratic(base):
        return np.array([gmpy2.jacobi(base, int(p)) == 1 for p in P])
    labels = {'cubic10': cubic(10), 'cubic2': cubic(2), 'quad10': quadratic(10)}
    print('primes %d, of which 1 mod 3: %d, %d s' % (len(P), one.sum(), time.time() - t), flush=True)

    res = {'L0': L0, 'L1': L1, 'lambda': lam,
           'cubic10': readings('cubic 10', labels['cubic10'], one), 'cubic2': readings('cubic 2', labels['cubic2'], one),
           'quad10': readings('quadratic 10 (positive control)', labels['quad10'], np.ones(len(P), bool))}
    json.dump(res, open(OUT, 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else bool(o)); print('written', OUT)
