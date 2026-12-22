"""Round 202, independent check (imports nothing from r202.py except for the last pointwise comparison).
 1. nu_p by enumeration (p <= 400) and by root solving (p > 400), S_k(j) for j <= 2e4, B_k(2e4).
 2. line mass L_k for k = 3, 6 with a plain sieve and np.convolve.
 3. psi at grid points <= 1e8 from a plain odd-only sieve; c_k on the window x <= 1e8/13.
 4. finite-window prediction of c_k from the zeros (1000 ordinates, both signs) for both windows; rule R6.
Output: writeup/data/study/r202_check.json."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'study', 'r202_check.json')
EG = 0.5772156649015329
res = {}

def plain_primes(n):                       # odd-only plain sieve, bytes
    s = np.ones((n + 1) // 2, dtype=np.uint8); s[0] = 0
    i = 3
    while i * i <= n:
        if s[i // 2]: s[i * i // 2::i] = 0
        i += 2
    return np.concatenate([[2], 2 * np.nonzero(s)[0] + 1])

def mang(k):
    f = [p for p in range(2, k + 1) if k % p == 0 and all(p % q for q in range(2, p))]
    return math.log(f[0]) if len(f) == 1 else 0.0

# 1. singular series by brute force
J = 20000
pr = plain_primes(2 * 10 ** 7)
tail = 1.0                                  # prod_{p > J} (1 - 2/p)/(1 - 1/p)^2, primes to 2e7, rest ~ exp(-1/(M ln M))
pp = pr[pr > J].astype(float)
tail = float(np.exp(np.sum(np.log1p(-1 / (pp - 1) ** 2)))) * math.exp(-1 / (2e7 * math.log(2e7)))
sb = {}
for k in [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15]:
    S = np.ones(J + 1)
    j = np.arange(J + 1)
    for p in pr[pr <= J]:
        p = int(p)
        if p <= 400:                        # enumeration of n mod p
            n = np.arange(p)
            nu_r = np.array([np.count_nonzero((n * (k * n + r)) % p == 0) for r in range(p)])
            nu = nu_r[j % p]
            S *= (1 - nu / p) / (1 - 1 / p) ** 2
        else:                               # roots: n = 0 and n = -j/k mod p (p does not divide k here)
            assert k % p
            S *= (1 - 2 / p) / (1 - 1 / p) ** 2
            S[::p] *= (1 - 1 / p) / (1 - 2 / p)      # the two roots coincide iff p | j
    S *= tail
    w = 1 - j[1:] / J
    B = float(np.sum(w * S[1:]) - J / 2)
    sb[k] = dict(B=B, target=-mang(k) / 2, S0=float(S[0]), S1=float(S[1]), S2=float(S[2]))
    print('B', k, round(B, 5), round(-mang(k) / 2, 5))
    if k == 3: S3 = S.copy()
res['B_2e4'] = sb
sys.path.insert(0, HERE)
import r202
S3m = r202.Sk_array(3, J, r202.small_primes(J))
res['max_diff_S3_vs_main'] = float(np.max(np.abs(S3 - S3m)))
print('max |S_3(j) check - main|', res['max_diff_S3_vs_main'])

# 2. line mass, k = 3 and 6, plain sieve to 1.2e8 + 200, np.convolve
Jl = 64
big = plain_primes(6 * 2 * 10 ** 7 + 200)
isp = np.zeros(6 * 2 * 10 ** 7 + 201, dtype=bool); isp[big] = True
tri = 1 - np.abs(np.arange(-Jl, Jl + 1)) / Jl
ln_out = {}
for k in [3, 6]:
    s1 = s2 = s3 = 0.0; cnt = 0
    for a in range(10 ** 6, 2 * 10 ** 7, 10 ** 6):
        n = np.arange(a + 1, a + 10 ** 6 + 1)
        lo = k * (a + 1) - Jl; hi = k * (a + 10 ** 6) + Jl
        t = np.arange(lo, hi + 1)
        lam = np.where(isp[lo:hi + 1], np.log(t), 0.0)
        W = np.convolve(lam, tri, 'valid')[::k][:len(n)]
        ln = np.where(isp[a + 1:a + 10 ** 6 + 1], np.log(n), 0.0)
        s1 += float(np.sum(ln * W)); s2 += float(ln.sum()); s3 += float(W.sum()); cnt += len(n)
    ln_out[k] = s1 / cnt - (s2 / cnt) * (s3 / cnt)
    print('L', k, ln_out[k])
res['L'] = ln_out
del isp, big

# 3. psi from a plain sieve to 1e8, c_k on x <= 1e8/13
KS = [1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
p8 = plain_primes(10 ** 8)
th = np.cumsum(np.log(p8))
pw = sorted((p ** a, math.log(p)) for p in p8[p8 <= 10 ** 4].tolist() for a in range(2, 27) if p ** a <= 10 ** 8)
pv = np.array([v for v, _ in pw], dtype=float); pc = np.concatenate([[0.0], np.cumsum([b for _, b in pw])])
def psi(q):
    i = np.searchsorted(p8, q, 'right')
    return np.where(i > 0, th[np.maximum(i - 1, 0)], 0.0) + pc[np.searchsorted(pv, q, 'right')]
res['psi_1e8'] = float(psi(np.array([1e8]))[0]); print('psi(1e8)', res['psi_1e8'], 'pi(1e8)', len(p8))
u = math.log(1e4) + 1e-4 * np.arange(0, 200000)
x = np.exp(u); x = x[x <= 1e8 / 13]
E = {k: (psi(k * x) - k * x) / np.sqrt(k * x) for k in KS}
c8 = {k: float(np.mean(E[1] * E[k])) for k in KS}
q = np.sort(np.concatenate([k * x[::50] for k in KS]))
res['max_diff_psi_vs_main'] = float(np.max(np.abs(psi(q) - r202.psi_at(q, 10 ** 8))))
print('max |psi check - main| on', len(q), 'points:', res['max_diff_psi_vs_main'])

# 4. finite-window prediction from the zeros
z = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt'))
M = 1000; zz = np.concatenate([z[:M], -z[:M]]); rho = 0.5 + 1j * zz
dg = zz[:, None] - zz[None, :]
def kern(a, b):
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(dg == 0, 1.0, (np.exp(1j * dg * b) - np.exp(1j * dg * a)) / (1j * dg * (b - a)))
def cfull(k): return r202.g(k) / math.sqrt(k)
main = json.load(open(os.path.join(HERE, '..', '..', 'data', 'study', 'r202.json')))['C']
a = math.log(1e4)
I9 = kern(a, a + main['lnrange']); I8 = kern(a, float(u[len(x) - 1]))
rows = {}
for k in KS:
    A = 1 / rho; Bc = np.conj(k ** (1j * zz) / rho)
    diagM = float(2 * np.sum(np.cos(z[:M] * math.log(k)) / (0.25 + z[:M] ** 2)))
    w9 = float(np.real(A @ I9 @ Bc)) + cfull(k) - diagM
    w8 = float(np.real(A @ I8 @ Bc)) + cfull(k) - diagM
    m9 = main['c_%g' % k]['c']
    rows['%g' % k] = dict(c_1e9=m9, win_1e9=w9, diff_1e9=m9 - w9, full=cfull(k), c_1e8=c8[k], win_1e8=w8, diff_1e8=c8[k] - w8)
    print('C', k, 'meas %.6f win %.6f diff %+.6f | full %.6f | 1e8: meas %.6f win %.6f diff %+.6f' % (m9, w9, m9 - w9, cfull(k), c8[k], w8, c8[k] - w8))
res['C'] = rows
res['R6_max_abs_diff_1e9'] = max(abs(r['diff_1e9']) for r in rows.values())
res['max_abs_diff_1e8'] = max(abs(r['diff_1e8']) for r in rows.values())
print('R6 max |c - c_win| (1e9 window):', res['R6_max_abs_diff_1e9'], ' (1e8 window):', res['max_abs_diff_1e8'])
json.dump(res, open(OUT, 'w'), indent=1)
