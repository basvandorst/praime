"""Round 198 (preregister/round198.txt): the class covariance at the macroscopic scale H = delta x, character by
character, against the zeros' law D_chi(delta) of fact 2050 and the sieve law of facts 2066-2067 as control.
Phase 'sieve': one segmented pass to ~1e10 accumulating Lambda(n) per cell of a geometric grid (u_j = 1e6 r^(j+1),
r = 1 + 2e-5) and per unit class mod 420 (96 columns + 1 column for the prime powers of 2, 3, 5, 7, which are also
listed explicitly); saved to the scratch folder. Phase 'analyse': V_chi(delta), cross terms, corners -> r198.json.
usage: python3 r198.py sieve | analyse | all"""
import os, sys, json, math, time, cmath
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study')
SCR = '/home/bas/.claude/jobs/984f6317/tmp/r198'
GAMMA = 0.5772156649015329
T0 = 1e6; XMAX = 2e9; LNR = math.log1p(2e-5); QM = 420
J = int(math.ceil(math.log(1e10 / T0) / LNR))                      # cells j = 0..J-1: [T0 r^j, T0 r^(j+1))
N = int(math.floor(math.log(XMAX / T0) / LNR))                      # x points u_j, j < N  (u_j <= 2e9)
SIEVE_END = int(T0 * math.exp(J * LNR)) + 2
UNITS = [a for a in range(QM) if math.gcd(a, QM) == 1]; COL = np.full(QM, 96, dtype=np.int64)
for i, a in enumerate(UNITS):
    COL[a] = i
DELTAS = sorted(set([round(0.05 * i, 2) for i in range(1, 81)] + [round(d0 + s * 0.01 * t, 2) for d0 in (1, 2, 3) for s in (-1, 1) for t in range(1, 10)]
                    + [round(4 - 0.01 * t, 2) for t in range(1, 10)]))
W3 = cmath.exp(2j * math.pi / 3); W6 = cmath.exp(1j * math.pi / 3); PR7 = [1, 3, 2, 6, 4, 5]     # powers of 3 mod 7
CHARS = {'zeta': (1, 0, None), 'chi3': (3, 1, {1: 1, 2: -1}), 'chi4': (4, 1, {1: 1, 3: -1}), 'chi5': (5, 0, {1: 1, 2: -1, 3: -1, 4: 1}),
         'chi5c': (5, 1, {1: 1, 2: 1j, 4: -1, 3: -1j}), 'chi7': (7, 1, {1: 1, 2: 1, 4: 1, 3: -1, 5: -1, 6: -1}),
         'chi7c3': (7, 0, {PR7[k]: W3 ** k for k in range(6)}), 'chi7c6': (7, 1, {PR7[k]: W6 ** k for k in range(6)})}
COMPLEX = ('chi5c', 'chi7c3', 'chi7c6')


def cell(n):
    """cell index + 1 of the integers n (row 0 collects n < T0)."""
    return np.maximum(np.floor(np.log(n / T0) / LNR).astype(np.int64), -1) + 1


def Lam(n):
    for p in range(2, n + 1):
        if n % p == 0:
            m = n
            while m % p == 0:
                m //= p
            return math.log(p) if m == 1 else 0.0
    return 0.0


def D_chi(name, d):
    q, a, ch = CHARS[name]
    if name == 'zeta':
        v = math.log(1 / d) - GAMMA - math.log(2 * math.pi) + 2 * math.log(1 + d) + ((2 + d) / d) * math.log(1 + d / 2)
        return v - 2 / d * sum(Lam(n) * ((1 + d) / n - 1) for n in range(2, int(1 + d) + 1))
    O0 = ((2 + d) / d) * math.log(1 + d / 2); O1 = (2 * (1 + d) / d) * math.log(1 + d) - O0
    v = math.log(q / (2 * math.pi * d)) - GAMMA + (O1 if a else O0)
    return v - 2 / d * sum(Lam(n) * complex(ch.get(n % q, 0)).real * ((1 + d) / n - 1) for n in range(2, int(1 + d) + 1))


def S_sieve(name, d):
    return math.log(CHARS[name][0] / (2 * math.pi * d)) + 1 - GAMMA


def corner_J(name, n):
    q, a, ch = CHARS[name]
    return -2 * Lam(n) * (1.0 if name == 'zeta' else complex(ch.get(n % q, 0)).real) / (n * (n - 1))


def sieve():
    t0 = time.time(); inc = np.zeros((J + 1, 97), dtype=np.float64)
    bounds = [2, 10 ** 7, 10 ** 8] + list(range(2 * 10 ** 8, SIEVE_END, 10 ** 8)) + [SIEVE_END]
    for s, e in zip(bounds[:-1], bounds[1:]):
        P = np.nonzero(C.primes_mask(s, e - s))[0].astype(np.int64) + s
        c = cell(P.astype(np.float64)); c0, c1 = int(c.min()), int(c.max())
        buf = np.bincount((c - c0) * 97 + COL[P % QM], weights=np.log(P.astype(np.float64)), minlength=(c1 - c0 + 1) * 97)
        inc[c0:c1 + 1] += buf.reshape(-1, 97)
        print('segment [%d, %d): %d primes, cells %d..%d, %.0f s' % (s, e, len(P), c0, c1, time.time() - t0), flush=True)
        del P, c, buf
    pp = []                                                           # prime powers p^k, k >= 2
    for p in C.small_primes(int(math.isqrt(SIEVE_END)) + 2).tolist():
        v = p * p; k = 2
        while v < SIEVE_END:
            cj = int(cell(np.array([float(v)]))[0]); inc[cj, COL[v % QM]] += math.log(p)
            if p in (2, 3, 5, 7):
                pp.append((p, k, v, cj))
            v *= p; k += 1
    np.savez_compressed(os.path.join(SCR, 'r198_psi_inc_mod420.npz'), inc=inc, units=np.array(UNITS), pp=np.array(pp, dtype=np.int64),
                        T0=T0, LNR=LNR, J=J, N=N)
    print('saved; psi(1e10) ~ %.1f; %.0f s' % (inc.sum(), time.time() - t0), flush=True)


def series(inc, pp):
    """cumulative psi_chi(u_j), j = 0..J-1, for every object (complex arrays)."""
    out = {}
    for name, (q, a, ch) in CHARS.items():
        if name == 'zeta':
            s = np.cumsum(inc.sum(axis=1))
        else:
            w = np.array([ch.get(u % q, 0) for u in UNITS], dtype=complex)
            v = inc[:, :96] @ w.real + 1j * (inc[:, :96] @ w.imag)
            for p, k, val, cj in pp.tolist():
                v[cj] += math.log(p) * complex(ch.get(val % q, 0))
            s = np.cumsum(v)
        out[name] = s[1:]                                              # drop row 0 (n < T0): s[j+1] = psi(u_j)
    return out


def analyse():
    t0 = time.time(); z = np.load(os.path.join(SCR, 'r198_psi_inc_mod420.npz'))
    S = series(z['inc'], z['pp']); u = T0 * np.exp(LNR * (np.arange(J) + 1)); ux = u[:N]
    oct_ = np.minimum((np.arange(N) * LNR / math.log(2)).astype(np.int64), 10); nb = 11
    names = list(CHARS); res = {'J': J, 'N': N, 'LNR': LNR, 'T0': T0, 'XMAX': XMAX, 'deltas': {}, 'objects': {n: [] for n in names}, 'cross': [], 'Q': [],
                                'subwindow': {}}
    half = N // 2
    def stat(arr):                                                    # mean, octave SE, half means
        m = float(arr.mean()); om = np.array([arr[oct_ == b].mean() for b in range(nb)])
        se = float(om.std(ddof=1) / math.sqrt(nb)) or float('nan')
        return m, se, [float(arr[:half].mean()), float(arr[half:].mean())], om.tolist()
    for d in DELTAS:
        k = int(round(math.log1p(d) / LNR)); dk = math.expm1(k * LNR); res['deltas'][str(d)] = dk
        Dl = {}
        for nm in names:
            Dl[nm] = S[nm][k:k + N] - S[nm][:N] - ((u[k:k + N] - ux) if nm == 'zeta' else 0.0)
            arr = np.abs(Dl[nm]) ** 2 / (dk * ux); m, se, hv, om = stat(arr)
            row = {'delta': d, 'delta_k': dk, 'k': k, 'V': m, 'SE': se, 'halves': hv, 'octaves': om, 'D': D_chi(nm, dk), 'S': S_sieve(nm, dk)}
            res['objects'][nm].append(row)
            if d in (0.1, 0.5, 1.0, 2.0, 3.0):
                sub = ux <= 2e7; res['subwindow']['%s_%s' % (nm, d)] = {'V': float(arr[sub].mean()), 'points': int(sub.sum())}
            if nm in COMPLEX:
                qq = Dl[nm] ** 2 / (dk * ux); mr, ser, _, _ = stat(qq.real); mi, sei, _, _ = stat(qq.imag)
                res['Q'].append({'name': nm, 'delta': d, 'ratio_re': mr / m, 'ratio_im': mi / m, 'z_re': mr / ser, 'z_im': mi / sei})
        if d == round(d * 20) / 20:                                   # regular grid only
            for i in range(len(names)):
                for j in range(i + 1, len(names)):
                    a, b = names[i], names[j]; c = Dl[a] * np.conj(Dl[b]) / (dk * ux)
                    norm = math.sqrt(res['objects'][a][-1]['V'] * res['objects'][b][-1]['V'])
                    mr, ser, _, _ = stat(c.real / norm); mi, sei, _, _ = stat(c.imag / norm)
                    res['cross'].append({'a': a, 'b': b, 'delta': d, 're': mr, 'im': mi, 'z_re': mr / ser, 'z_im': (mi / sei if sei == sei else 0.0)})
        if d in (0.1, 0.5, 1.0, 2.0, 3.0):
            print('delta %.2f: ' % d + '; '.join('%s %.4f+-%.4f (D %.4f, S %.4f)' % (nm, r['V'], r['SE'], r['D'], r['S']) for nm, r in ((nm, res['objects'][nm][-1]) for nm in names)), flush=True)
    # corners: one-sided slopes from the 9 fine points on each side
    res['corners'] = []
    for nm in names:
        rows = {r['delta']: r for r in res['objects'][nm]}
        for d0 in (1, 2, 3):
            L = [(rows[round(d0 - 0.01 * t, 2)]['delta_k'], rows[round(d0 - 0.01 * t, 2)]['V']) for t in range(1, 10)]
            R = [(rows[round(d0 + 0.01 * t, 2)]['delta_k'], rows[round(d0 + 0.01 * t, 2)]['V']) for t in range(1, 10)]
            sl = np.polyfit([a for a, _ in L], [b for _, b in L], 1)[0]; sr = np.polyfit([a for a, _ in R], [b for _, b in R], 1)[0]
            Jp = corner_J(nm, d0 + 1)
            # the same estimator applied to D_chi itself (finite-difference bias of the slopes)
            dl = np.polyfit([a for a, _ in L], [D_chi(nm, a) for a, _ in L], 1)[0]; dr = np.polyfit([a for a, _ in R], [D_chi(nm, a) for a, _ in R], 1)[0]
            res['corners'].append({'name': nm, 'delta0': d0, 'slope_left': float(sl), 'slope_right': float(sr), 'jump': float(sr - sl), 'J': Jp, 'jump_of_D': float(dr - dl)})
    json.dump(res, open(os.path.join(OUT, 'r198.json'), 'w'))
    np.savez_compressed(os.path.join(OUT, 'r198_psichi.npz'), **{nm: S[nm] for nm in names}, T0=T0, LNR=LNR)
    print('corners: ' + '; '.join('%s@%d: %+.3f (J %+.3f)' % (c['name'], c['delta0'], c['jump'], c['J']) for c in res['corners']))
    print('done %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if what in ('sieve', 'all'):
        sieve()
    if what in ('analyse', 'all'):
        analyse()
