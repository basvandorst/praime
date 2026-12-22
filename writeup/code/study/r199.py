#!/usr/bin/env python3
"""Round 199: is there a third layer?  Correlation of local statistics at a prime with the
macroscopic error of a buffered far window.

Registration: writeup/data/study/preregister/round199.txt.  Stages (run in this order):
  sieve     primes to XMAX = 1.3e9 + 1e3 as a uint32 file (SCRATCH/primes.u32) and the block
            cumulative sums of ln p (SCRATCH/cum.npy, blocks of BS primes).
  main      one pass over the primes p in [1e7, 1e9): g (gap after p), N_H (primes in
            (p, p+H]), M(p) = psi(13p//10) - psi(11p//10) - 0.2 p (prime powers included);
            raw arrays p.u32, g.u16, nh.u16, m.f64 in SCRATCH.
  stats     bins of log10 p (width 0.1), standardised arrays, pooled and per-decade Pearson
            correlations r_A..r_D, shift-test SE (200 shifts of 20,000 primes), slopes, variance
            reading, injection control; -> r199.json.
  farfield  numerical check of the far-field step on the exact singular series (pairs and
            triples): sum_{d in (A, 3A]} (S(d) - 1) -> -ln(3)/2 and the triple version -> -ln 3.
Run each as  (ulimit -v 800000; timeout 600 nice .venv/bin/python3 writeup/code/study/r199.py STAGE).
"""
import os, sys, json, math, time
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np

SCRATCH = '/home/bas/.claude/jobs/984f6317/tmp/r199'
HERE = os.path.dirname(os.path.abspath(__file__))
JSON = os.path.join(HERE, 'r199.json')
XMAX = 1_300_000_000 + 1000
PLO, PHI = 10 ** 7, 10 ** 9
H = 2000
BS = 1 << 20                      # primes per block
NSHIFT, SHIFT = 200, 20_000
GAMMA = 0.5772156649015329

def pth(name): return os.path.join(SCRATCH, name)

def load_json():
    return json.load(open(JSON)) if os.path.exists(JSON) else {}

def save_json(d):
    json.dump(d, open(JSON, 'w'), indent=1, sort_keys=True)

# ------------------------------------------------------------------ stage sieve
def base_primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

def stage_sieve():
    os.makedirs(SCRATCH, exist_ok=True)
    B = base_primes(int(XMAX ** 0.5) + 2)
    SEG = 1 << 25; lo = 2; t0 = time.time(); npr = 0
    cum = [0.0]; tot = 0.0; carry = 0          # cumulative ln p at every BS-th prime
    with open(pth('primes.u32'), 'wb') as f:
        while lo < XMAX + 1:
            hi = min(lo + SEG, XMAX + 1); seg = np.ones(hi - lo, bool)
            for p in B.tolist():
                if p * p >= hi: break
                st = max(p * p, (lo + p - 1) // p * p); seg[st - lo::p] = False
            P = (lo + np.nonzero(seg)[0]).astype(np.uint32)
            P.tofile(f)
            L = np.log(P.astype(np.float64))
            # block boundaries inside this segment
            k = 0
            while True:
                nxt = BS - carry                   # primes needed to finish the current block
                if k + nxt > len(P): break
                tot += float(L[k:k + nxt].sum()); cum.append(tot); k += nxt; carry = 0
            tot += float(L[k:].sum()); carry += len(P) - k
            npr += len(P); lo = hi
    np.save(pth('cum.npy'), np.array(cum))
    d = load_json(); d['sieve'] = {'xmax': XMAX, 'n_primes': npr, 'blocks': len(cum) - 1,
                                   'seconds': round(time.time() - t0, 1)}
    save_json(d); print(d['sieve'])

# ------------------------------------------------------------------ stage main
class Theta:
    """theta(y) = sum_{q <= y} ln q from the prime file, with a small block cache."""
    def __init__(self):
        self.cum = np.load(pth('cum.npy')); self.nb = len(self.cum) - 1
        self.size = os.path.getsize(pth('primes.u32')) // 4
        self.first = np.array([self.block(j)[0] for j in range(self.nblocks())], dtype=np.int64)
        self.cache = {}
    def nblocks(self): return (self.size + BS - 1) // BS
    def block(self, j):
        return np.fromfile(pth('primes.u32'), dtype=np.uint32, count=BS, offset=4 * BS * j)
    def cs(self, j):
        if j not in self.cache:
            if len(self.cache) > 4: self.cache.pop(next(iter(self.cache)))
            P = self.block(j).astype(np.int64)
            c = np.concatenate(([0.0], np.cumsum(np.log(P.astype(np.float64)))))
            self.cache[j] = (P, c)
        return self.cache[j]
    def theta(self, y):
        """y: int64 array (any order)."""
        y = np.asarray(y, dtype=np.int64); out = np.zeros(len(y))
        j = np.searchsorted(self.first, y, side='right') - 1     # block containing the largest prime <= y
        j = np.clip(j, 0, self.nblocks() - 1)
        for jj in np.unique(j):
            sel = np.nonzero(j == jj)[0]; P, c = self.cs(int(jj))
            out[sel] = self.cum[jj] + c[np.searchsorted(P, y[sel], side='right')]
        return out
    def psi(self, y):
        y = np.asarray(y, dtype=np.int64); out = self.theta(y)
        k = 2
        while (1 << k) <= int(y.max()):
            r = np.floor(y.astype(np.float64) ** (1.0 / k)).astype(np.int64)
            r = np.where((r + 1) ** k <= y, r + 1, r); r = np.where(r ** k > y, r - 1, r)
            out += self.theta(r); k += 1
        return out

def stage_main():
    th = Theta(); t0 = time.time()
    files = {n: open(pth(n), 'wb') for n in ('p.u32', 'g.u16', 'nh.u16', 'm.f64')}
    n_out = 0; nb = th.nblocks(); maxnh = 0
    for j in range(nb):
        P = th.block(j).astype(np.int64)
        if P[-1] < PLO or P[0] >= PHI: continue
        ext = np.concatenate((P, th.block(j + 1).astype(np.int64)[:4000])) if j + 1 < nb else P
        sel = np.nonzero((P >= PLO) & (P < PHI))[0]
        p = P[sel]
        g = ext[sel + 1] - p
        nh = np.searchsorted(ext, p + H, side='right') - (sel + 1)
        assert nh.max() < 4000 - 1
        y2 = (13 * p) // 10; y1 = (11 * p) // 10
        m = th.psi(y2) - th.psi(y1) - 0.2 * p
        p.astype(np.uint32).tofile(files['p.u32']); g.astype(np.uint16).tofile(files['g.u16'])
        nh.astype(np.uint16).tofile(files['nh.u16']); m.astype(np.float64).tofile(files['m.f64'])
        n_out += len(p); maxnh = max(maxnh, int(nh.max()))
        print('block', j, 'p[0]', int(P[0]), 'n_out', n_out, 't', round(time.time() - t0, 1), flush=True)
    for f in files.values(): f.close()
    d = load_json(); d['main'] = {'n': n_out, 'max_nh': maxnh, 'max_g': None, 'seconds': round(time.time() - t0, 1)}
    save_json(d); print(d['main'])

# ------------------------------------------------------------------ stage stats
def read(name, dtype, a=0, b=None, count=None):
    if b is not None: count = b - a
    return np.fromfile(pth(name), dtype=dtype, count=-1 if count is None else count, offset=a * np.dtype(dtype).itemsize)

def cyc_dot(L, M, k, chunk=1 << 22):
    """sum_i L[i] M[(i+k) % n] in float64 by chunks (L, M float32 arrays of equal length)."""
    n = len(L); s = 0.0
    for a in range(0, n, chunk):
        b = min(a + chunk, n); i0 = (a + k) % n; i1 = i0 + (b - a)
        if i1 <= n: Ms = M[i0:i1]
        else: Ms = np.concatenate((M[i0:], M[:i1 - n]))
        s += float(np.dot(L[a:b].astype(np.float64), Ms.astype(np.float64)))
    return s

def stage_stats():
    t0 = time.time(); d = load_json()
    p = read('p.u32', np.uint32); n = len(p)
    edges = [10 ** (7 + 0.1 * i) for i in range(21)]; edges[0] = PLO; edges[-1] = PHI
    idx = np.searchsorted(p, np.array(edges, dtype=np.float64)).tolist(); idx[-1] = n
    binx = [float(p[a:b].astype(np.float64).mean()) for a, b in zip(idx[:-1], idx[1:])]
    del p
    # raw per-bin moments (float64); standardised float32 arrays written to disk bin by bin
    bins = []; maxg = 0
    outf = {k: open(pth('L%s.f32' % k), 'wb') for k in ('A', 'B', 'C', 'D', 'A2', 'C2')}; outf['M'] = open(pth('Mt.f32'), 'wb')
    for a, b, x in zip(idx[:-1], idx[1:], binx):
        rec = {'x_mean': x, 'n': b - a, 'ln_x': math.log(x)}
        mm = read('m.f64', np.float64, a, b); mm0 = mm - mm.mean()
        rec['m_mean'] = float(mm.mean()); rec['m_sd'] = float(mm.std())
        (mm0 / mm.std()).astype(np.float32).tofile(outf['M']); del mm
        lp = np.log(read('p.u32', np.uint32, a, b).astype(np.float64))
        def put(key, name, arr):            # one variable at a time (memory): moments, cov with M, standardised file
            rec[name + '_mean'] = float(arr.mean()); rec[name + '_sd'] = float(arr.std())
            rec['cov_%s_m' % name] = float(np.mean((arr - arr.mean()) * mm0))
            ((arr - arr.mean()) / arr.std()).astype(np.float32).tofile(outf[key])
        gg = read('g.u16', np.uint16, a, b).astype(np.float64); maxg = max(maxg, int(gg.max()))
        put('A', 'g', gg); put('B', 'cls', (gg % 6 == 0).astype(np.float64)); put('A2', 'g2', gg / lp); del gg
        nn = read('nh.u16', np.uint16, a, b).astype(np.float64)
        put('C', 'nh', nn); put('D', 'par', 1.0 - 2.0 * (nn % 2)); put('C2', 'n2', nn * lp / H); del nn, lp, mm0
        rec['slope_A'] = rec['cov_g_m'] / rec['g_sd'] ** 2; rec['slope_C'] = rec['cov_nh_m'] / rec['nh_sd'] ** 2
        rec['varM_over_0.2x'] = rec['m_sd'] ** 2 / (0.2 * x)
        rec['var_nh_MS'] = H / rec['ln_x'] ** 2 * (math.log(x / H) + 1 - GAMMA - math.log(2 * math.pi))
        bins.append(rec)
    for f in outf.values(): f.close()
    d['main']['max_g'] = maxg
    Mt = read('Mt.f32', np.float32)
    d['bins'] = bins
    dec = {'1e7-1e8': (idx[0], idx[10]), '1e8-1e9': (idx[10], idx[20]), 'pooled': (0, n)}
    res = {}
    for key in ('A', 'B', 'C', 'D', 'A2', 'C2'):      # A2, C2: post-hoc detrended reading (g/ln p, N_H ln p/H), not registered
        L = read('L%s.f32' % key, np.float32); res[key] = {}
        for name, (a, b) in dec.items():
            r = cyc_dot(L[a:b], Mt[a:b], 0) / (b - a)
            rk = []
            for jsh in range(1, NSHIFT + 1):
                k = SHIFT * jsh
                rk.append(cyc_dot(L[a:b], Mt[a:b], k) / (b - a))
            rk = np.array(rk); se = float(rk.std(ddof=1))
            res[key][name] = {'n': b - a, 'r': r, 'se_shift': se, 'z': r / se, 'se_indep': (b - a) ** -0.5,
                              'shift_mean': float(rk.mean()), 'shift_mean_se': float(rk.std(ddof=1) / len(rk) ** 0.5)}
        print(key, {k: (round(v['r'], 7), round(v['se_shift'], 7), round(v['z'], 2)) for k, v in res[key].items()}, flush=True)
        del L
    # injection control: M' = M~ + a L~_A
    a_inj = 1e-3; L = read('LA.f32', np.float32)
    r_inj = sum(cyc_dot(L[a:b], (Mt[a:b] + a_inj * L[a:b]).astype(np.float32), 0) for a, b in zip(idx[:-1], idx[1:])) / n
    res['injection'] = {'a': a_inj, 'r_A_injected': r_inj, 'r_A': res['A']['pooled']['r']}
    d['results'] = res
    # decade summaries of the slopes and the variance reading
    summ = {}
    for name, (lo, hi) in (('1e7-1e8', (0, 10)), ('1e8-1e9', (10, 20))):
        bb = bins[lo:hi]; w = np.array([r['n'] for r in bb], float); w /= w.sum()
        summ[name] = {k: float(np.dot(w, [r[k] for r in bb])) for k in ('slope_A', 'slope_C', 'varM_over_0.2x', 'x_mean', 'g_sd', 'nh_sd', 'm_sd')}
        lx = math.log(summ[name]['x_mean'])
        summ[name]['slope_A_pred'] = math.log(3) / (2 * (lx - 1)); summ[name]['slope_C_pred'] = -math.log(3) / 2 * (1 + 1 / lx)
        summ[name]['r_A_pred'] = summ[name]['slope_A_pred'] * summ[name]['g_sd'] / summ[name]['m_sd']
        summ[name]['r_C_pred'] = summ[name]['slope_C_pred'] * summ[name]['nh_sd'] / summ[name]['m_sd']
    d['decades'] = summ
    d['stats_seconds'] = round(time.time() - t0, 1)
    save_json(d); print(json.dumps(summ, indent=1)); print('seconds', d['stats_seconds'])

# ------------------------------------------------------------------ stage farfield
def stage_farfield():
    """sum_{d in (A, 3A]} (S(d) - 1) and the triple version with a fixed g, on the exact singular series."""
    t0 = time.time()
    AMAX = 100_000; N3 = int(3.4 * AMAX) + 2
    spf = np.zeros(N3, np.int64)
    for i in range(2, N3):
        if spf[i] == 0: spf[i::i][spf[i::i] == 0] = i
    def pf(nn):
        out = []
        while nn > 1:
            q = int(spf[nn]); out.append(q)
            while nn % q == 0: nn //= q
        return out
    PR = base_primes(2_000_000).astype(np.float64)
    C2 = float(np.prod(1 - 1 / (PR[1:] - 1) ** 2))                           # twin prime constant
    C3 = float(np.prod((1 - 3 / PR[2:]) / (1 - 1 / PR[2:]) ** 3))             # p >= 5
    def S2(dd):
        if dd % 2: return 0.0
        return 2 * C2 * math.prod((q - 1) / (q - 2) for q in pf(dd) if q > 2)
    def S3(gg, dd):     # S({0, g, d}) for distinct 0, g, d
        if gg % 2 or dd % 2: return 0.0
        v = 1.0
        for q in (2, 3):
            nu = len({0 % q, gg % q, dd % q}); v *= (1 - nu / q) / (1 - 1 / q) ** 3
        v *= C3
        for q in set(pf(gg) + pf(dd) + pf(abs(dd - gg))):
            if q <= 3: continue
            nu = len({0, gg % q, dd % q}); v *= (1 - nu / q) / (1 - 3 / q)
        return v
    # smooth window phi(t): cosine ramps 0.8->1.2 and 2.6->3.4 around (1, 3); sharp edges give O(1) parity noise
    def phi(t):
        if t <= 0.8 or t >= 3.4: return 0.0
        if t < 1.2: return 0.5 - 0.5 * math.cos(math.pi * (t - 0.8) / 0.4)
        if t <= 2.6: return 1.0
        return 0.5 + 0.5 * math.cos(math.pi * (t - 2.6) / 0.8)
    tt = np.linspace(0.8, 3.4, 260001); target = -0.5 * float(np.trapezoid([phi(t) / t for t in tt], tt))
    out = {'C2': C2, 'C3': C3, 'pair': {}, 'triple': {}, 'pair_sharp': {}, 'window': 'cosine ramps 0.8-1.2, 2.6-3.4'}
    for A in (20_000, 100_000):
        ds = range(int(0.8 * A), int(3.4 * A) + 1)
        w = [phi(dd / A) for dd in ds]
        out['pair'][str(A)] = sum(wi * (S2(dd) - 1) for wi, dd in zip(w, ds))
        out['pair_sharp'][str(A)] = sum(S2(dd) - 1 for dd in range(A + 1, 3 * A + 1))
        for gg in (2, 6, 30, 210):
            Sg = S2(gg)
            out['triple']['g=%d,A=%d' % (gg, A)] = sum(wi * (S3(gg, dd) / Sg - 1) for wi, dd in zip(w, ds))
    out['target_pair'] = target; out['target_triple'] = 2 * target; out['target_pair_sharp'] = -math.log(3) / 2
    out['seconds'] = round(time.time() - t0, 1)
    d = load_json(); d['farfield'] = out; save_json(d); print(json.dumps(out, indent=1))

# ------------------------------------------------------------------ stage zeros
def stage_zeros():
    """Control: M(p) against the explicit formula truncated at the 40,000 zeros, at every 5000th prime."""
    t0 = time.time(); d = load_json()
    gam = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt'), usecols=0)
    rho = 0.5 + 1j * gam
    p = np.array(np.memmap(pth('p.u32'), dtype=np.uint32, mode='r')[::5000]).astype(np.int64); m = np.array(np.memmap(pth('m.f64'), dtype=np.float64, mode='r')[::5000])
    y2 = (13 * p) // 10; y1 = (11 * p) // 10
    mz = np.empty(len(p))
    for i in range(0, len(p), 50):
        a, b = i, min(i + 50, len(p))
        l2 = np.log(y2[a:b].astype(np.float64))[:, None]; l1 = np.log(y1[a:b].astype(np.float64))[:, None]
        s = ((np.exp(rho[None, :] * l2) - np.exp(rho[None, :] * l1)) / rho[None, :]).sum(axis=1)
        mz[a:b] = -2 * s.real - 0.5 * (np.log1p(-1.0 / y2[a:b] ** 2) - np.log1p(-1.0 / y1[a:b] ** 2))
    out = {'n_points': len(p), 'zeros': len(gam), 'corr_all': float(np.corrcoef(m, mz)[0, 1])}
    for name, lo, hi in (('1e7-1e8', PLO, 10 ** 8), ('1e8-1e9', 10 ** 8, PHI)):
        sel = (p >= lo) & (p < hi); w = 1.0 / np.log(p[sel].astype(np.float64)); w /= w.sum()   # prime density weight (points are equally spaced in the prime index already; w corrects nothing large)
        x = p[sel].astype(np.float64)
        out[name] = {'corr': float(np.corrcoef(m[sel], mz[sel])[0, 1]),
                     'varM_over_0.2x_primes': float(np.mean(m[sel] ** 2 / (0.2 * x))),
                     'varM_over_0.2x_zeros': float(np.mean(mz[sel] ** 2 / (0.2 * x))),
                     'resid_var_over_0.2x': float(np.mean((m[sel] - mz[sel]) ** 2 / (0.2 * x)))}
    out['seconds'] = round(time.time() - t0, 1); d['zeros'] = out; save_json(d); print(json.dumps(out, indent=1))

if __name__ == '__main__':
    {'sieve': stage_sieve, 'main': stage_main, 'stats': stage_stats, 'farfield': stage_farfield, 'zeros': stage_zeros}[sys.argv[1]]()
