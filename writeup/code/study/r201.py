#!/usr/bin/env python3
"""Round 201: the far-field charge of the sieve layer, read in windows of fixed ratio and
shrinking offset.  Registration: writeup/data/study/preregister/round201.txt.

Stages (run in this order; each under (ulimit -v 1500000; timeout 1800 nice .venv/bin/python3 r201.py STAGE)):
  sieve     primes to XMAX = 1.3e9 + 1e3 (SCRATCH/primes.u32) and block cumulative ln p (cum.npy).
  farfield  exact pair singular series S(d) to DMAX = 1e7, F0(L) = sum_{d<=L} (S(d) - 1), the MS constant
            C, the edge terms e_W of the registered windows, the near-window sum-rule prediction;
            uses only the primes' residues, no M.
  main      one pass over the primes p in [1e7, 1e9): g, M_W for W1, W2, W3, W3b, N (raw float32 files),
            float64 per-bin sums and the g histogram per bin.
  uniform   E_u[M_W] per bin: the 1/ln n weighted mean of M_W(n) over all integers of the bin, through the
            prime powers (sum_q Lambda(q) G(ceil(q/c))) and a direct block sum of the lengths.
  stats     standardised arrays, r_W (pooled, per decade), shift-test SE, slopes, sum rule D_W, rules.
  post      recompute the summaries (sum rule, R3, R5, variance reading) from the stored bins and results
            (used after the d = 0 indexing fix of the farfield stage, see notes/FARFIELD_22DEC.md).
Results: writeup/data/study/r201.json.
"""
import os, sys, json, math, time
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np

SCRATCH = '/home/bas/.claude/jobs/984f6317/tmp/r201'
HERE = os.path.dirname(os.path.abspath(__file__))
JSON = os.path.join(HERE, '..', '..', 'data', 'study', 'r201.json')
XMAX = 1_300_000_000 + 1000
PLO, PHI = 10 ** 7, 10 ** 9
BS = 1 << 20
NSHIFT, SHIFT = 200, 20_000
DMAX = 10_000_000
C2 = 0.6601618158468696          # twin prime constant
# windows: name -> ((a_num, a_den), (b_num, b_den)) meaning (floor(p a_num/a_den), floor(p b_num/b_den)]
WIN = {'W1': ((11, 10), (13, 10)), 'W2': ((101, 100), (103, 100)), 'W3': ((1001, 1000), (1003, 1000)),
       'W3b': ((1003, 1000), (1009, 1000)), 'N': ((1, 1), (1001, 1000))}
BASE = ['W1', 'W2', 'W3', 'W3b', 'N']
RATIO3 = ['W1', 'W2', 'W3', 'W3b']
CS = sorted({c for w in WIN.values() for c in w}, key=lambda c: c[0] / c[1])   # the 8 distinct lookup points
EDGES = [10 ** (7 + 0.1 * i) for i in range(21)]; EDGES[0] = PLO; EDGES[-1] = PHI
NB = 20

def pth(n): return os.path.join(SCRATCH, n)
def load_json(): return json.load(open(JSON)) if os.path.exists(JSON) else {}
def save_json(d): json.dump(d, open(JSON, 'w'), indent=1, sort_keys=True)
def cname(c): return '%d_%d' % c
def lnratio(w): a, b = WIN[w]; return math.log((b[0] / b[1] - 1) / (a[0] / a[1] - 1))

def base_primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

# ---------------------------------------------------------------- sieve (as round 199)
def stage_sieve():
    os.makedirs(SCRATCH, exist_ok=True)
    B = base_primes(int(XMAX ** 0.5) + 2)
    SEG = 1 << 25; lo = 2; t0 = time.time(); npr = 0
    cum = [0.0]; tot = 0.0; carry = 0
    with open(pth('primes.u32'), 'wb') as f:
        while lo < XMAX + 1:
            hi = min(lo + SEG, XMAX + 1); seg = np.ones(hi - lo, bool)
            for p in B.tolist():
                if p * p >= hi: break
                st = max(p * p, (lo + p - 1) // p * p); seg[st - lo::p] = False
            P = (lo + np.nonzero(seg)[0]).astype(np.uint32); P.tofile(f)
            L = np.log(P.astype(np.float64)); k = 0
            while True:
                nxt = BS - carry
                if k + nxt > len(P): break
                tot += float(L[k:k + nxt].sum()); cum.append(tot); k += nxt; carry = 0
            tot += float(L[k:].sum()); carry += len(P) - k
            npr += len(P); lo = hi
    np.save(pth('cum.npy'), np.array(cum))
    d = load_json(); d['sieve'] = {'xmax': XMAX, 'n_primes': npr, 'seconds': round(time.time() - t0, 1)}
    save_json(d); print(d['sieve'])

class Theta:
    def __init__(self):
        self.cum = np.load(pth('cum.npy')); self.size = os.path.getsize(pth('primes.u32')) // 4
        self.first = np.array([self.block(j)[0] for j in range(self.nblocks())], dtype=np.int64); self.cache = {}
    def nblocks(self): return (self.size + BS - 1) // BS
    def block(self, j): return np.fromfile(pth('primes.u32'), dtype=np.uint32, count=BS, offset=4 * BS * j)
    def cs(self, j):
        if j not in self.cache:
            if len(self.cache) > 6: self.cache.pop(next(iter(self.cache)))
            P = self.block(j).astype(np.int64)
            self.cache[j] = (P, np.concatenate(([0.0], np.cumsum(np.log(P.astype(np.float64))))))
        return self.cache[j]
    def theta(self, y):
        y = np.asarray(y, dtype=np.int64); out = np.zeros(len(y))
        j = np.clip(np.searchsorted(self.first, y, side='right') - 1, 0, self.nblocks() - 1)
        for jj in np.unique(j):
            sel = np.nonzero(j == jj)[0]; P, c = self.cs(int(jj))
            out[sel] = self.cum[jj] + c[np.searchsorted(P, y[sel], side='right')]
        return out
    def psi(self, y):
        y = np.asarray(y, dtype=np.int64); out = self.theta(y); k = 2
        while (1 << k) <= int(y.max()):
            r = np.floor(y.astype(np.float64) ** (1.0 / k)).astype(np.int64)
            r = np.where((r + 1) ** k <= y, r + 1, r); r = np.where(r ** k > y, r - 1, r)
            out += self.theta(r); k += 1
        return out

# ---------------------------------------------------------------- farfield (exact S(d), edge terms)
def stage_farfield():
    t0 = time.time(); os.makedirs(SCRATCH, exist_ok=True)
    S = np.zeros(DMAX + 1); S[2::2] = 2 * C2; S[0] = 1.0        # S[0] = 1 so that the d = 0 term of cumsum(S - 1) is 0
    for q in base_primes(DMAX)[1:].tolist():
        S[q::q] *= (q - 1.0) / (q - 2.0)
    F0 = np.cumsum(S - 1.0)                          # F0[L] = sum_{1<=d<=L} (S(d) - 1); F0[0] = 0
    np.save(pth('F0.npy'), F0)
    L = np.arange(100_000, DMAX + 1)
    Cms = float(np.mean(F0[L] + 0.5 * np.log(L)))
    C_bands = {str(a): float(np.mean(F0[a:10 * a] + 0.5 * np.log(np.arange(a, 10 * a)))) for a in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6)}
    out = {'C_MS': Cms, 'C_bands': C_bands, 'C_MS_formula_half_1_minus_gamma_minus_ln2pi': 0.5 * (1 - 0.5772156649015329 - math.log(2 * math.pi)),
           'S_check': {'S2': S[2], 'S6': S[6], 'S30': S[30], 'S210': S[210]}, 'edge': {}}
    # edge terms from the primes' residues: primes p in [1e6, cap), subsampled to <= 2e6 values
    Pall = np.fromfile(pth('primes.u32'), dtype=np.uint32)
    for w, (a, b) in WIN.items():
        cap = min(XMAX, int(DMAX * b[1] / (b[0] - b[1])))
        i0, i1 = np.searchsorted(Pall, [10 ** 6, cap]); step = max(1, (i1 - i0) // 2_000_000)
        sel = Pall[i0:i1:step].astype(np.int64)
        ao = (sel * a[0]) // a[1] - sel; bo = (sel * b[0]) // b[1] - sel
        val = F0[bo] - F0[ao]
        rec = {'n_primes': len(sel), 'p_range': [int(sel[0]), int(sel[-1])], 'mean_F0diff': float(val.mean()),
               'sd_F0diff': float(val.std())}
        if w != 'N':
            rec['ln_ratio'] = lnratio(w); rec['e_W'] = rec['mean_F0diff'] + 0.5 * lnratio(w)
            # by decade of p, to see the finite-offset trend
            rec['by_decade'] = {}
            for lo in (10 ** 6, 10 ** 7, 10 ** 8):
                m = (sel >= lo) & (sel < 10 * lo)
                if m.sum() > 1000: rec['by_decade'][str(lo)] = float(val[m].mean()) + 0.5 * lnratio(w)
        out['edge'][w] = rec
    # near-window sum rule prediction per bin: mean over primes of F0(floor(p/1000)) (every 50th prime)
    i0, i1 = np.searchsorted(Pall, [PLO, PHI]); sel = Pall[i0:i1:50].astype(np.int64); h = sel // 1000
    bi = np.clip(np.searchsorted(np.array(EDGES, float), sel.astype(float), side='right') - 1, 0, NB - 1)
    out['N_sumrule_pred_bins'] = [float(F0[h[bi == k]].mean()) for k in range(NB)]
    out['N_mean_lnh_bins'] = [float(np.log(h[bi == k]).mean()) for k in range(NB)]
    out['F0_small'] = F0[:4001].tolist()
    out['seconds'] = round(time.time() - t0, 1)
    d = load_json(); d['farfield'] = out; save_json(d)
    print(json.dumps({k: v for k, v in out.items() if k not in ('F0_small',)}, indent=1))

# ---------------------------------------------------------------- main
def stage_main():
    th = Theta(); t0 = time.time()
    files = {'p': open(pth('p.u32'), 'wb'), 'g': open(pth('g.u16'), 'wb')}
    for w in BASE: files[w] = open(pth('M_%s.f32' % w), 'wb')
    sums = {w: {'sumM': np.zeros(NB), 'sumM2': np.zeros(NB), 'sumgM': np.zeros(NB)} for w in BASE}
    nbin = np.zeros(NB, np.int64); sumg = np.zeros(NB); sumg2 = np.zeros(NB); ghist = np.zeros((NB, 4096), np.int64)
    edges = np.array(EDGES, float); n_out = 0; nb = th.nblocks()
    for j in range(nb):
        P = th.block(j).astype(np.int64)
        if P[-1] < PLO or P[0] >= PHI: continue
        ext = np.concatenate((P, th.block(j + 1).astype(np.int64)[:10])) if j + 1 < nb else P
        sel = np.nonzero((P >= PLO) & (P < PHI))[0]; p = P[sel]; g = ext[sel + 1] - p
        bi = np.clip(np.searchsorted(edges, p.astype(float), side='right') - 1, 0, NB - 1)
        ys = {c: (p * c[0]) // c[1] for c in CS}
        ps = {c: th.psi(ys[c]) for c in CS}
        p.astype(np.uint32).tofile(files['p']); g.astype(np.uint16).tofile(files['g'])
        np.add.at(nbin, bi, 1); np.add.at(sumg, bi, g.astype(float)); np.add.at(sumg2, bi, g.astype(float) ** 2)
        np.add.at(ghist, (bi, np.minimum(g, 4095)), 1)
        for w in BASE:
            a, b = WIN[w]; m = ps[b] - ps[a] - (ys[b] - ys[a]).astype(float)
            m.astype(np.float32).tofile(files[w])
            np.add.at(sums[w]['sumM'], bi, m); np.add.at(sums[w]['sumM2'], bi, m * m); np.add.at(sums[w]['sumgM'], bi, m * g)
        n_out += len(p)
        print('block', j, 'p0', int(P[0]), 'n', n_out, 't', round(time.time() - t0, 1), flush=True)
    for f in files.values(): f.close()
    np.save(pth('ghist.npy'), ghist)
    d = load_json()
    d['main'] = {'n': n_out, 'nbin': nbin.tolist(), 'sumg': sumg.tolist(), 'sumg2': sumg2.tolist(),
                 'sums': {w: {k: v.tolist() for k, v in s.items()} for w, s in sums.items()},
                 'seconds': round(time.time() - t0, 1)}
    save_json(d); print({k: d['main'][k] for k in ('n', 'seconds')})

# ---------------------------------------------------------------- uniform reference
def T_em(m):
    """sum_{n=2}^{m-1} 1/ln n by Euler-Maclaurin (the constant at the lower limit cancels in differences)."""
    from scipy.special import expi
    m = np.asarray(m, dtype=np.float64); u = m - 1.0
    f = lambda t: 1.0 / np.log(t); fp = lambda t: -1.0 / (t * np.log(t) ** 2)
    return (expi(np.log(u)) - expi(np.log(2.0))) + 0.5 * (f(2.0) + f(u)) + (fp(u) - fp(2.0)) / 12.0

def stage_uniform():
    t0 = time.time(); d = load_json()
    E = np.array(EDGES, float); Ei = np.array([int(round(e)) for e in EDGES], np.int64)
    TE = T_em(Ei.astype(float))                       # T at the bin edges
    # 1. sum_q Lambda(q) G_bin(ceil(q/c)) for each lookup point c, by chunks of prime powers
    U = {cname(c): np.zeros(NB) for c in CS}
    P = np.fromfile(pth('primes.u32'), dtype=np.uint32)
    small = base_primes(int(XMAX ** 0.5) + 2); pp = []; lam = []
    for r in small.tolist():
        q = r * r
        while q <= XMAX: pp.append(q); lam.append(math.log(r)); q *= r
    chunks = [(P[i:i + 4_000_000].astype(np.int64), None) for i in range(0, len(P), 4_000_000)] + [(np.array(pp, np.int64), np.array(lam))]
    for q, L in chunks:
        Lq = np.log(q.astype(float)) if L is None else L
        for c in CS:
            m = -((-q * c[1]) // c[0])                 # ceil(q * den / num)
            Tm = T_em(np.maximum(m, 2).astype(float))
            for k in range(NB):
                lo, hi = Ei[k], Ei[k + 1]
                inside = m < hi
                G = np.where(inside, TE[k + 1] - np.where(m > lo, Tm, TE[k]), 0.0)
                U[cname(c)][k] += float(np.dot(Lq, G))
    # 2. direct block sums over every integer of the bin: sum 1/ln n and sum floor(c n)/ln n
    Tdir = np.zeros(NB); Ldir = {cname(c): np.zeros(NB) for c in CS}
    for k in range(NB):
        lo, hi = int(Ei[k]), int(Ei[k + 1])
        for s in range(lo, hi, 5_000_000):
            n = np.arange(s, min(s + 5_000_000, hi), dtype=np.int64); w = 1.0 / np.log(n.astype(float))
            Tdir[k] += float(w.sum())
            for c in CS: Ldir[cname(c)][k] += float(np.dot(((n * c[0]) // c[1]).astype(float), w))
    out = {'T_em_bins': (TE[1:] - TE[:-1]).tolist(), 'T_direct_bins': Tdir.tolist(), 'Eu': {}}
    for w, (a, b) in WIN.items():
        num = U[cname(b)] - U[cname(a)] - (Ldir[cname(b)] - Ldir[cname(a)])
        out['Eu'][w] = (num / Tdir).tolist()
    out['seconds'] = round(time.time() - t0, 1); d['uniform'] = out; save_json(d)
    print('T check (max rel diff)', float(np.max(np.abs(TE[1:] - TE[:-1] - Tdir) / Tdir)))
    print(json.dumps(out['Eu'], indent=0)); print('seconds', out['seconds'])

# ---------------------------------------------------------------- stats
def read(name, dtype, a=0, b=None):
    cnt = -1 if b is None else b - a
    return np.fromfile(pth(name), dtype=dtype, count=cnt, offset=a * np.dtype(dtype).itemsize)

def cyc_dot(L, M, k, chunk=1 << 22):
    n = len(L); s = 0.0
    for a in range(0, n, chunk):
        b = min(a + chunk, n); i0 = (a + k) % n; i1 = i0 + (b - a)
        Ms = M[i0:i1] if i1 <= n else np.concatenate((M[i0:], M[:i1 - n]))
        s += float(np.dot(L[a:b].astype(np.float64), Ms.astype(np.float64)))
    return s

def summaries(d):
    """Sum rule, R3, R5 and the variance reading from the stored bins and results (also stage post)."""
    ff = d['farfield']; res = d['results']; bins = d['bins']; n = sum(q['n'] for q in bins)
    idx10 = sum(q['n'] for q in bins[:10])
    dec = {'1e7-1e8': (0, idx10, 0, 10), '1e8-1e9': (idx10, n, 10, 20), 'pooled': (0, n, 0, 20)}
    for k, q in enumerate(bins): q['D_pred_N'] = ff['N_sumrule_pred_bins'][k]
    # sum rule D_W per decade and pooled, SE from the bin scatter
    sr = {}
    for w in BASE + ['W5']:
        sr[w] = {}
        for name, (a, b, k0, k1) in dec.items():
            bb = bins[k0:k1]; wn = np.array([q['n'] for q in bb], float); wn /= wn.sum(); Dv = np.array([q['D_%s' % w] for q in bb])
            Dm = float(np.dot(wn, Dv)); nb_ = len(bb); se = float(math.sqrt(np.dot(wn ** 2, (Dv - Dm) ** 2) * nb_ / (nb_ - 1)))
            if w == 'N': pred = float(np.dot(wn, [q['D_pred_N'] for q in bb]))
            else: pred = -0.5 * lnratio(w) + ff['edge'][w]['e_W'] if w != 'W5' else -0.5 * (lnratio('W3') + lnratio('W3b')) + ff['edge']['W3']['e_W'] + ff['edge']['W3b']['e_W']
            sr[w][name] = {'D': Dm, 'se_scatter': se, 'pred': pred, 'z_vs_pred': (Dm - pred) / se, 'z_vs_zero': Dm / se}
    # combination of the four ratio-3 windows (pooled, inverse variance)
    comb = {}
    for name in dec:
        wv = np.array([1 / sr[w][name]['se_scatter'] ** 2 for w in RATIO3]); Dv = np.array([sr[w][name]['D'] for w in RATIO3])
        pv = np.array([sr[w][name]['pred'] for w in RATIO3])
        D3 = float(np.dot(wv, Dv) / wv.sum()); se3 = float(wv.sum() ** -0.5); pr = float(np.dot(wv, pv) / wv.sum())
        comb[name] = {'D3': D3, 'se': se3, 'pred': pr, 'z_vs_pred': (D3 - pr) / se3, 'z_vs_zero': D3 / se3}
    sr['comb3'] = comb; d['sumrule'] = sr
    # R3 homogeneity of the natural slopes (pooled)
    # natural slopes in psi per unit gap from the DETRENDED gap (g/ln p), per bin: r_bin sd(M)/(sd(g/ln p) ln x);
    # pooled as the n-weighted bin mean; SE = SE(r) scaled by the prediction's own conversion b_pred/r_pred.
    # (The raw per-bin slope Cov(g, M)/Var g, 'slope_W' in bins, carries the within-bin trend of g, round 199 section 6.)
    bounds = np.concatenate(([0], np.cumsum([q['n'] for q in bins])))
    if os.path.exists(pth('L.f32')) and 'r_bin' not in bins[0]:
        Lf = read('L.f32', np.float32)
        for w in [k for k in res if k != 'perm']:
            Mt = read('Mt_%s.f32' % w, np.float32)
            for k, q in enumerate(bins):
                a, b = int(bounds[k]), int(bounds[k + 1])
                q.setdefault('r_bin', {})[w] = float(np.dot(Lf[a:b].astype(np.float64), Mt[a:b].astype(np.float64))) / (b - a)
                q.setdefault('slope_detr', {})[w] = q['r_bin'][w] * q['M_sd_%s' % w] / (q['g2_sd'] * q['ln_x'])
            del Mt
        del Lf
    for w in res:
        if w == 'perm': continue
        for name in dec:
            q = res[w][name]; bb = bins[dec[name][2]:dec[name][3]]; wn = np.array([t['n'] for t in bb], float); wn /= wn.sum()
            q['b_pred_binmean'] = float(np.dot(wn, [t['slope_pred_%s' % w] for t in bb]))
            q['b_detr'] = float(np.dot(wn, [t['slope_detr'][w] for t in bb]))
            q['b_detr_se'] = q['se_shift'] * abs(q['b_pred_binmean'] / q['r_pred']) if q['r_pred'] != 0 else q['b_nat_se']
    bv = np.array([res[w]['pooled']['b_detr'] for w in RATIO3]); sv = np.array([res[w]['pooled']['b_detr_se'] for w in RATIO3])
    bbar = float(np.sum(bv / sv ** 2) / np.sum(1 / sv ** 2)); chi2 = float(np.sum((bv - bbar) ** 2 / sv ** 2))
    d['R3'] = {'b_nat': bv.tolist(), 'se': sv.tolist(), 'b_bar': bbar, 'b_bar_se': float(np.sum(1 / sv ** 2) ** -0.5), 'chi2_3dof': chi2, 'pass': chi2 < 11.3}
    # near window R5
    rn = res['N']['pooled']; bb = bins; wn = np.array([q['n'] for q in bb], float); wn /= wn.sum()
    bpred = rn['b_pred_binmean']; blead = float(np.dot(wn, [q['slope_pred_N_leading'] for q in bb])); bN = rn['b_detr']; seN = rn['b_detr_se']
    d['R5'] = {'b_N': bN, 'se': seN, 'b_pred': bpred, 'b_pred_leading': blead, 'ratio_minus_1': bN / bpred - 1,
               'r_ratio_minus_1': rn['r'] / rn['r_pred'] - 1, 'pass': abs(bN - bpred) < max(3 * seN, 0.05 * abs(bpred))}
    # variance reading against the zeros
    V = {'W1': 0.13336, 'W2': 0.05083, 'W3': 0.00943, 'W3b': 0.02212, 'W5': 0.02727, 'N': 0.00531}
    d['variance_reading'] = {w: {name: float(np.dot(wn[k0:k1] / wn[k0:k1].sum(), [q['M_sd_%s' % w] ** 2 / (V[w] * q['x_mean']) for q in bins[k0:k1]])) for name, (a, b, k0, k1) in dec.items()} for w in V}


def stage_post():
    d = load_json(); summaries(d); save_json(d)
    print(json.dumps({'sumrule': d['sumrule'], 'R3': d['R3'], 'R5': d['R5']}, indent=1))

def stage_stats():
    t0 = time.time(); d = load_json(); ff = d['farfield']; un = d['uniform']; mn = d['main']
    p = read('p.u32', np.uint32); n = len(p)
    idx = np.searchsorted(p, np.array(EDGES, float)).tolist(); idx[-1] = n
    assert [b - a for a, b in zip(idx[:-1], idx[1:])] == mn['nbin']
    ALL = BASE + ['W5', 'comb']
    outf = {w: open(pth('Mt_%s.f32' % w), 'wb') for w in ALL}; outf['L'] = open(pth('L.f32'), 'wb')
    bins = []; ghist = np.load(pth('ghist.npy')); F0 = np.array(ff['F0_small']); Cms = ff['C_MS']
    for k, (a, b) in enumerate(zip(idx[:-1], idx[1:])):
        pp = p[a:b].astype(np.float64); lp = np.log(pp); x = float(pp.mean()); lx = math.log(x)
        rec = {'n': b - a, 'x_mean': x, 'ln_x': lx}
        g = read('g.u16', np.uint16, a, b).astype(np.float64); g2 = g / lp
        rec['g_mean'] = float(g.mean()); rec['g_sd'] = float(g.std()); rec['g2_sd'] = float(g2.std())
        ((g2 - g2.mean()) / g2.std()).astype(np.float32).tofile(outf['L']); del g2, lp, pp
        g0 = g - g.mean(); Ms = {}
        for w in BASE: Ms[w] = read('M_%s.f32' % w, np.float32, a, b).astype(np.float64)
        Ms['W5'] = Ms['W3'] + Ms['W3b']
        wts = {w: 1.0 / Ms[w].var() for w in RATIO3}
        Ms['comb'] = sum(wts[w] * Ms[w] for w in RATIO3)
        beta = math.log(3) / (2 * (lx - 1))
        rec['beta_pred'] = beta; rec['comb_weights'] = wts
        for w in ALL:
            m = Ms[w]; m0 = m - m.mean(); sd = float(m.std())
            rec['M_mean_%s' % w] = float(m.mean()); rec['M_sd_%s' % w] = sd
            rec['slope_%s' % w] = float(np.mean(g0 * m0)) / rec['g_sd'] ** 2
            (m0 / sd).astype(np.float32).tofile(outf[w])
            if w in RATIO3: rec['slope_pred_%s' % w] = beta
            elif w == 'W5': rec['slope_pred_%s' % w] = 2 * beta
            elif w == 'comb': rec['slope_pred_%s' % w] = beta * sum(wts.values())
            if w in BASE:   # sum rule: prime-sampled mean (float64 sums of main) minus the uniform mean
                rec['D_%s' % w] = mn['sums'][w]['sumM'][k] / mn['nbin'][k] - un['Eu'][w][k]
        rec['D_W5'] = rec['D_W3'] + rec['D_W3b']
        # near window: predicted curve E[M_N | g] and its regression slope over the g histogram
        h = x / 1000.0; lam = lx; F0s = lambda L: -0.5 * math.log(L) + Cms
        gs = np.nonzero(ghist[k])[0]; cnt = ghist[k][gs].astype(float)
        cumF0 = np.cumsum(F0)              # cumF0[i] = sum_{t<=i} F0[t]
        Eg = np.array([lam - gg + 2 * F0s(h) - F0[gg] - ((gg - 1) * F0s(h) - cumF0[gg - 1]) / (lam - 1) for gg in gs])
        gbar = np.dot(cnt, gs) / cnt.sum(); rec['slope_pred_N'] = float(np.dot(cnt * (gs - gbar), Eg) / np.dot(cnt, (gs - gbar) ** 2))
        rec['slope_pred_N_leading'] = -1 + (math.log(h) - float(np.dot(cnt, np.log(gs)) / cnt.sum())) / (2 * (lam - 1))
        rec['D_pred_N'] = ff['N_sumrule_pred_bins'][k]
        del Ms, g, g0
        bins.append(rec); print('bin', k, 'done', round(time.time() - t0, 1), flush=True)
    for f in outf.values(): f.close()
    d['bins'] = bins
    # correlations with shift-test SE
    L = read('L.f32', np.float32)
    dec = {'1e7-1e8': (idx[0], idx[10], 0, 10), '1e8-1e9': (idx[10], idx[20], 10, 20), 'pooled': (0, n, 0, 20)}
    res = {}; rng = np.random.default_rng(201)
    for w in ALL:
        Mt = read('Mt_%s.f32' % w, np.float32); res[w] = {}
        for name, (a, b, k0, k1) in dec.items():
            r = cyc_dot(L[a:b], Mt[a:b], 0) / (b - a)
            rk = np.array([cyc_dot(L[a:b], Mt[a:b], SHIFT * j) / (b - a) for j in range(1, NSHIFT + 1)])
            se = float(rk.std(ddof=1)); bb = bins[k0:k1]; wn = np.array([q['n'] for q in bb], float); wn /= wn.sum()
            r_pred = float(np.dot(wn, [q['slope_pred_%s' % w] * q['g_sd'] / q['M_sd_%s' % w] for q in bb]))
            kappa = float(np.dot(wn, [q['M_sd_%s' % w] / q['g_sd'] for q in bb]))
            res[w][name] = {'n': b - a, 'r': r, 'se_shift': se, 'se_indep': (b - a) ** -0.5, 'r_pred': r_pred,
                            'z_vs_pred': (r - r_pred) / se, 'z_vs_zero': r / se, 'shift_mean': float(rk.mean()),
                            'kappa': kappa, 'b_nat': r * kappa, 'b_nat_se': se * kappa, 'b_nat_pred': r_pred * kappa,
                            'b_nat_binmean': float(np.dot(wn, [q['slope_%s' % w] for q in bb]))}
        # R4: random relabelling of g within bins (20 permutations), pooled
        rp = []
        for _ in range(20):
            s = 0.0
            for a, b in zip(idx[:-1], idx[1:]):
                s += float(np.dot(rng.permutation(L[a:b]).astype(np.float64), Mt[a:b].astype(np.float64)))
            rp.append(s / n)
        res[w]['perm'] = {'r_values': rp, 'mean': float(np.mean(rp)), 'max_abs': float(np.max(np.abs(rp))), 'bound_3_over_sqrt_n': 3 / math.sqrt(n)}
        print(w, {k: (round(v['r'], 7), round(v['se_shift'], 7), round(v['r_pred'], 7), round(v['z_vs_pred'], 2), round(v['z_vs_zero'], 2)) for k, v in res[w].items() if k != 'perm'}, flush=True)
        del Mt
    d['results'] = res
    summaries(d)
    d['stats_seconds'] = round(time.time() - t0, 1); save_json(d)
    print(json.dumps({'sumrule': d['sumrule'], 'R3': d['R3'], 'R5': d['R5'], 'variance_reading': d['variance_reading']}, indent=1)); print('seconds', d['stats_seconds'])

if __name__ == '__main__':
    {'sieve': stage_sieve, 'farfield': stage_farfield, 'main': stage_main, 'uniform': stage_uniform, 'stats': stage_stats, 'post': stage_post}[sys.argv[1]]()
