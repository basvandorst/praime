"""Round 192 (preregister/round192.txt): the covariance matrix of the block counts of primes in residue classes, in the
character basis. For each character chi mod q, X_chi = sum_a conj(chi(a)) N_a per block; prediction (P)
E|X_chi|^2 = (H/lam^2)(B + ln cond chi), B = ln(x/H) + 1 - gamma - ln 2pi; cross terms zero. usage: python3 r192.py"""
import os, json, math, time, cmath
import numpy as np
from sympy import totient, divisors
import common as C, r47

OUT = r47.OUT; PATH = os.path.join(OUT, 'r192.json')
GAMMA = 0.5772156649015329
L0, L1 = 103 * 10 ** 10, 1031 * 10 ** 9
HS = (1000, 3000); QS = (7, 9, 15)


def characters(q):
    """all Dirichlet characters mod q as dicts unit -> complex value, with their conductors (kernel test).
    Built by the Chinese remainder theorem from the cyclic groups mod p^k (odd p, primitive root) and mod 4."""
    import itertools
    from sympy import primitive_root, factorint, n_order
    units = [a for a in range(1, q) if math.gcd(a, q) == 1]; phi = len(units)
    parts = []                                                   # per prime power: list of functions unit -> value
    for p, k in factorint(q).items():
        pk = p ** k
        if p == 2:
            assert k <= 2, 'moduli with 8 | q are not handled'
            fs = [lambda u: 1.0] if k == 1 else [lambda u: 1.0, lambda u: 1.0 if u % 4 == 1 else -1.0]
        else:
            g = int(primitive_root(pk)); o = pk - pk // p
            dl = {}; x = 1
            for j in range(o):
                dl[x] = j; x = x * g % pk
            fs = [(lambda u, t=t, dl=dl, pk=pk, o=o: cmath.exp(2j * math.pi * t * dl[u % pk] / o)) for t in range(o)]
        parts.append(fs)
    chars = []
    for combo in itertools.product(*parts):
        val = {u: complex(np.prod([f(u) for f in combo])) for u in units}
        chars.append(val)
    assert len(chars) == phi and all(abs(val[a * b % q] - val[a] * val[b]) < 1e-9 for val in chars for a in units for b in units)
    out = []
    for val in chars:
        cond = min(f for f in divisors(q) if all(abs(val[u] - 1) < 1e-9 for u in units if (u - 1) % f == 0))
        out.append((cond, val))
    return units, sorted(out, key=lambda t: t[0])


def block_counts(H, q, units):
    out = {a: [] for a in units}
    for s in range(L0, L1, 10 ** 8):
        W = min(10 ** 8, L1 - s); W -= W % H
        P = np.nonzero(C.primes_mask(s, W))[0].astype(np.int64) + s; blk = (P - s) // H
        for a in units:
            out[a].append(np.bincount(blk[P % q == a], minlength=W // H))
    return {a: np.concatenate(v).astype(np.float64) for a, v in out.items()}


if __name__ == '__main__':
    t0 = time.time(); lam = float(np.mean(np.log(np.linspace(L0, L1, 1001)))); res = {'lambda': lam, 'L0': L0, 'L1': L1}
    for H in HS:
        B = math.log(math.exp(lam) / H) + 1 - GAMMA - math.log(2 * math.pi)
        for q in QS:
            units, chars = characters(q); cnt = block_counts(H, q, units); M = len(cnt[units[0]])
            X = []
            for cond, val in chars:
                x = sum(np.conj(val[a]) * cnt[a] for a in units); x = x - x.mean(); X.append(x)
            rows = []
            for i, (cond, val) in enumerate(chars):
                s2 = np.abs(X[i]) ** 2; m2 = float(s2.mean()); se = float(s2.std() / math.sqrt(M))
                P = H / lam ** 2 * (B + math.log(cond)); altq = H / lam ** 2 * (B + math.log(q))
                altm = H / lam ** 2 * (B + sum(math.log(c) for c, _ in chars) / len(chars))
                rows.append({'conductor': cond, 'mean_abs2': m2, 'se': se, 'P': P, 'ratio_P': m2 / P, 'z_P': (m2 - P) / se,
                             'ratio_altq': m2 / altq, 'z_altq': (m2 - altq) / se, 'ratio_altmean': m2 / altm, 'z_altmean': (m2 - altm) / se})
            cross = []
            for i in range(len(chars)):
                for j in range(i + 1, len(chars)):
                    c = np.mean(X[i] * np.conj(X[j])) / math.sqrt(np.mean(np.abs(X[i]) ** 2) * np.mean(np.abs(X[j]) ** 2))
                    cross.append({'i': i, 'j': j, 're': float(c.real), 'im': float(c.imag), 'z_re': float(c.real * math.sqrt(M)), 'z_im': float(c.imag * math.sqrt(M))})
            nbig = sum(1 for c in cross if abs(c['z_re']) > 3 or abs(c['z_im']) > 3)
            res['H%d_q%d' % (H, q)] = {'H': H, 'q': q, 'B': B, 'blocks': M, 'characters': rows, 'cross': cross, 'cross_over_3sigma': nbig}
            print('H=%d q=%d (%d blocks): ' % (H, q, M) + '; '.join('cond %d: ratio %.4f (z %+.1f; vs ln q z %+.1f, vs mean z %+.1f)' %
                  (r['conductor'], r['ratio_P'], r['z_P'], r['z_altq'], r['z_altmean']) for r in rows) + '; cross > 3 sigma: %d of %d; %d s' % (nbig, len(cross), time.time() - t0), flush=True)
    r1 = all(abs(r['z_P']) <= 3 for q in (9, 15) for r in res['H1000_q%d' % q]['characters'])
    r2 = all(r['z_altq'] < -3 and r['z_altmean'] < -3 for q in (9, 15) for r in res['H1000_q%d' % q]['characters'] if r['conductor'] == 3)
    res['R1_pass'] = r1; res['R2_pass'] = r2; print('R1 %s R2 %s' % (r1, r2))
    res['seconds'] = time.time() - t0; json.dump(res, open(PATH, 'w'), indent=1); print('written', PATH)
