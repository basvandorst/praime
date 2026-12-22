#!/usr/bin/env python3
"""Round 196: the variance of primes in (x, (1+delta)x] on the primes themselves (fact 2050).

Registration: writeup/data/study/preregister/round196.txt.  Stages (run in this order):
  psi     one segmented sieve pass 2..1.03e10; psi(x) (prime powers included) at the ln-grid points
          y_i = ln 10 + i h, h = 1e-5, saved to SCRATCH/psi_grid.npy (float64, ~2.07e6 points).
  main    A(delta) (Hann mean over ln x in [1e3, 2e9] of Delta^2/(delta x)), octave spread, the
          double mean of the theorem, the h = 2e-5 subgrid, the corner second differences; -> r196.json.
  window  the finite-window off-diagonal term W(delta) from the 40,000 zeros; -> r196.json (updated).
Run each as  (ulimit -v 1000000; timeout 1500 nice .venv/bin/python3 writeup/code/study/r196.py STAGE).
"""
import sys, os, json, math, time
import numpy as np

SCRATCH = '/home/bas/.claude/jobs/984f6317/tmp/r196'
HERE = os.path.dirname(os.path.abspath(__file__))
JSON = os.path.join(HERE, 'r196.json')
ZFILE = os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')
H = 1e-5; Y0 = math.log(10.0); YTOP = math.log(1.03e10)
N = int(math.floor((YTOP - Y0) / H)) + 1                     # grid points y_i = Y0 + i H <= YTOP
W0, W1 = math.log(1e3), math.log(2e9)                        # the window
if os.environ.get('R196_WINDOW'):                             # override for the check script (e.g. "1e3,2e7")
    W0, W1 = (math.log(float(v)) for v in os.environ['R196_WINDOW'].split(','))
    JSON = os.path.join(HERE, 'r196_win%s.json' % os.environ['R196_WINDOW'].split(',')[1])
GAMMA = 0.5772156649015329; LN2PI = math.log(2 * math.pi)
COARSE = [round(0.05 * j, 2) for j in range(1, 81)]
CORNERS = [1.0, 2.0, 3.0, 4.0, 1.5]
FINE = sorted({round(d0 + 0.005 * j, 3) for d0 in CORNERS for j in range(-20, 21)})

def grid():
    ys = Y0 + H * np.arange(N); return ys, np.exp(ys)

def kidx(delta): return int(round(math.log1p(delta) / H))     # realised delta = exp(k H) - 1

def mangoldt_terms(ymax):
    """(n, Lambda(n)) for prime powers n <= ymax (ymax small)."""
    out = []
    for n in range(2, int(ymax) + 1):
        m, p = n, 2
        while p * p <= m and m % p: p += 1
        p = p if p * p <= m else m
        while m % p == 0: m //= p
        if m == 1: out.append((n, math.log(p)))
    return out

def D(delta, corner=True):
    """fact 2050 closed form; corner=False drops the prime-power sum (the smooth continuation)."""
    v = (math.log(1 / delta) - GAMMA - LN2PI + 2 * math.log1p(delta)
         + (2 + delta) / delta * math.log1p(delta / 2))
    if corner:
        v -= 2 / delta * sum(L * ((1 + delta) / n - 1) for n, L in mangoldt_terms(1 + delta))
    return v

def S_sieve(delta): return math.log(1 / delta) + 1 - GAMMA - LN2PI

# ------------------------------------------------------------------ stage psi
def base_primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

def stage_psi():
    os.makedirs(SCRATCH, exist_ok=True)
    ys, xs = grid(); XTOP = int(1.03e10)
    B = base_primes(int(XTOP ** 0.5) + 2)
    psi = np.zeros(N); tot = 0.0; npr = 0; SEG = 1 << 26; lo = 2; t0 = time.time()
    counts = {}
    while lo < XTOP + 1:
        hi = min(lo + SEG, XTOP + 1); seg = np.ones(hi - lo, bool)
        for p in B.tolist():
            if p * p >= hi: break
            st = max(p * p, (lo + p - 1) // p * p); seg[st - lo::p] = False
        P = lo + np.nonzero(seg)[0]; npr += len(P)
        c = np.concatenate(([0.0], np.cumsum(np.log(P))))
        i0, i1 = np.searchsorted(xs, lo), np.searchsorted(xs, hi)
        psi[i0:i1] = tot + c[np.searchsorted(P, xs[i0:i1], side='right')]
        tot += c[-1]
        for mark in (10 ** 9, 2 * 10 ** 9, 10 ** 10):
            if lo <= mark < hi: counts['pi(%d)' % mark] = npr - int(len(P) - np.searchsorted(P, mark, side='right'))
        lo = hi
        if (lo // SEG) % 20 == 0: print('  sieve at %.2e, %.0f s' % (lo, time.time() - t0), flush=True)
    pw = sorted((p ** k, math.log(p)) for p in B.tolist() for k in range(2, 40) if p ** k <= XTOP)
    pn = np.array([t[0] for t in pw], float); pc = np.concatenate(([0.0], np.cumsum([t[1] for t in pw])))
    psi += pc[np.searchsorted(pn, xs, side='right')]
    np.save(os.path.join(SCRATCH, 'psi_grid.npy'), psi)
    info = {'N': N, 'h': H, 'y0': Y0, 'primes_to_1e10': npr, 'prime_powers': len(pw), 'theta(1e10)': tot,
            'psi_last_grid_point': float(psi[-1]), 'x_last': float(xs[-1]), 'seconds': time.time() - t0, **counts}
    json.dump(info, open(os.path.join(SCRATCH, 'psi_info.json'), 'w'), indent=1); print(info)

# ------------------------------------------------------------------ stage main
def hann(ys):
    w = np.zeros(len(ys)); m = (ys >= W0) & (ys <= W1); L = W1 - W0
    w[m] = 1 - np.cos(2 * math.pi * (ys[m] - W0) / L); return w / w.sum(), m

def stage_main():
    ys, xs = grid(); psi = np.load(os.path.join(SCRATCH, 'psi_grid.npy'))
    w, m = hann(ys); idx = np.nonzero(m)[0]; i0, i1 = idx[0], idx[-1] + 1
    oct_edges = [math.log(1e3 * 2 ** j) for j in range(21)]
    oct_sl = [(np.searchsorted(ys, oct_edges[j]), np.searchsorted(ys, oct_edges[j + 1])) for j in range(20)]
    res = {'h': H, 'window': [1e3, 2e9], 'L': W1 - W0, 'n_window_points': int(i1 - i0), 'rows': []}
    def one(delta_nom, full):
        k = kidx(delta_nom); dk = math.expm1(k * H)
        Delta = psi[k:k + N - k] - psi[:N - k] - dk * xs[:N - k]        # defined for i < N - k
        assert i1 <= N - k
        V = Delta ** 2 / (dk * xs[:N - k])
        A = float(np.dot(w[:N - k], V))
        row = {'delta_nom': delta_nom, 'delta': dk, 'k': k, 'A': A, 'D': D(dk), 'D_nocorner': D(dk, False), 'S': S_sieve(dk)}
        if full:
            octs = [float(V[a:b].mean()) for a, b in oct_sl]
            row['octaves'] = octs; row['SE_oct'] = float(np.std(octs, ddof=1) / math.sqrt(len(octs)))
            w2 = w[:N - k:2]; row['A_h2'] = float(np.dot(w2, V[::2]) / w2.sum())
            # double mean: R(X_i) = (2/(delta X_i^2)) sum_{j<=i} Delta_j^2 x_j h ; Hann mean over ln X
            cum = np.cumsum(Delta ** 2 * xs[:N - k]) * H
            R = 2 * cum / (dk * xs[:N - k] ** 2); row['A_double'] = float(np.dot(w[:N - k], R))
            row['R_min_window'] = float(R[i0:i1].min()); row['R_max_window'] = float(R[i0:i1].max())
        return row
    t0 = time.time()
    for d in COARSE:
        r = one(d, True); r['grid'] = 'coarse'; res['rows'].append(r)
        print('coarse delta %.2f  A %.5f  D %.5f  S %.5f  SE %.4f  A_double %.5f  A_h2 %.5f  [%.0f s]' %
              (d, r['A'], r['D'], r['S'], r['SE_oct'], r['A_double'], r['A_h2'], time.time() - t0), flush=True)
    for d in FINE:
        r = one(d, False); r['grid'] = 'fine'; res['rows'].append(r)
    fine = {r['delta_nom']: r for r in res['rows'] if r['grid'] == 'fine'}
    res['corners'] = []
    for d0 in CORNERS:
        a = lambda d: fine[round(d, 3)]
        sdA = a(d0 + 0.1)['A'] - 2 * a(d0)['A'] + a(d0 - 0.1)['A']
        sdD = a(d0 + 0.1)['D'] - 2 * a(d0)['D'] + a(d0 - 0.1)['D']
        sdN = a(d0 + 0.1)['D_nocorner'] - 2 * a(d0)['D_nocorner'] + a(d0 - 0.1)['D_nocorner']
        dl = np.array([round(d0 - 0.005 * j, 3) for j in range(1, 21)]); dr = np.array([round(d0 + 0.005 * j, 3) for j in range(1, 21)])
        sl = np.polyfit([a(d)['delta'] for d in dl], [a(d)['A'] for d in dl], 1)[0]
        sr = np.polyfit([a(d)['delta'] for d in dr], [a(d)['A'] for d in dr], 1)[0]
        slD = np.polyfit([a(d)['delta'] for d in dl], [a(d)['D'] for d in dl], 1)[0]
        srD = np.polyfit([a(d)['delta'] for d in dr], [a(d)['D'] for d in dr], 1)[0]
        n = d0 + 1; pred = 0.0 if n != int(n) else -2 * dict(mangoldt_terms(n)).get(int(n), 0.0) / (n * (n - 1))
        c = {'delta0': d0, 'SD_A': sdA, 'SD_D': sdD, 'SD_D_nocorner': sdN, 'jump_pred': pred,
             'jump_fit_A': float(sr - sl), 'jump_fit_D': float(srD - slD)}
        res['corners'].append(c); print(c)
    json.dump(res, open(JSON, 'w'), indent=1)

# ------------------------------------------------------------------ stage window
def stage_window():
    res = json.load(open(JSON)); g = np.loadtxt(ZFILE)[:, -1] if np.loadtxt(ZFILE, max_rows=2).ndim > 1 else np.loadtxt(ZFILE)
    g = np.asarray(g, float); assert g[0] > 14.13 and g[0] < 14.14, g[:3]
    L = W1 - W0; yc = (W0 + W1) / 2
    def K(theta):
        z = theta * L / 2
        with np.errstate(divide='ignore', invalid='ignore'):
            s = np.where(z == 0, 1.0, np.sin(z) / z) * np.where(np.abs(np.abs(z) - math.pi) < 1e-12, 0.5, math.pi ** 2 / (math.pi ** 2 - z ** 2))
        return np.exp(1j * theta * yc) * s
    # check K against quadrature of the Hann weight
    yy = np.linspace(W0, W1, 200001); ww = 1 - np.cos(2 * math.pi * (yy - W0) / L); ww /= np.trapezoid(ww, yy)
    for th in (0.3, 2.0, 7.5):
        kq = np.trapezoid(ww * np.exp(1j * th * yy), yy); assert abs(kq - K(np.array([th]))[0]) < 1e-8, (th, kq, K(np.array([th])))
    def Wterm(delta, gz, band):
        c = (np.exp((0.5 + 1j * gz) * math.log1p(delta)) - 1) / (0.5 + 1j * gz)
        tot = 0.0; j = 1
        while True:
            d = gz[j:] - gz[:-j]
            if d.min() >= band: break
            mk = d < band
            tot += 4 * np.real(np.sum(c[:-j][mk] * np.conj(c[j:][mk]) * K(-d[mk])))   # K(gamma_n - gamma_m), n < m
            j += 1
        # mixed-sign pairs (gamma_n, -gamma_m) with gamma_n + gamma_m < band
        nb = int(np.searchsorted(gz, band))
        for n in range(nb):
            mk = gz[:nb] + gz[n] < band
            tot += 2 * np.real(np.sum(c[n] * c[:nb][mk] * K(gz[n] + gz[:nb][mk])))
        return tot / delta
    g1000 = g[g < 1000]; t0 = time.time()
    for r in res['rows']:
        if r['grid'] != 'coarse': continue
        r['W'] = Wterm(r['delta'], g, 60.0); r['W_band30'] = Wterm(r['delta'], g, 30.0); r['W_T1000'] = Wterm(r['delta'], g1000, 60.0)
        print('delta %.2f  A-D %+.5f  W %+.5f  (band 30: %+.5f, T<1000: %+.5f)  A-D-W %+.5f  [%.0f s]' %
              (r['delta'], r['A'] - r['D'], r['W'], r['W_band30'], r['W_T1000'], r['A'] - r['D'] - r['W'], time.time() - t0), flush=True)
    res['window_term'] = {'zeros': int(len(g)), 'band': 60.0, 'kernel': 'Hann, L = %.6f' % L}
    json.dump(res, open(JSON, 'w'), indent=1)

if __name__ == '__main__':
    {'psi': stage_psi, 'main': stage_main, 'window': stage_window}[sys.argv[1]]()
