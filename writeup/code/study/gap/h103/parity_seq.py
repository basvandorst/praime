"""D(Y) mod 2 on a window of length L at Y0: segmented d(n), then tests of structure.
D(Y) = sum_{n<=Y} d(n) = 2*sum_{a<=sqrt Y} floor(Y/a) - floor(sqrt Y)^2.
Tests: bit balance, autocorrelation, Berlekamp-Massey linear complexity (first NBM bits),
FFT spectrum flatness, run-length statistics. Also d_half parity structure check.
"""
import numpy as np, sys, json, time
Y0 = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**12
L  = int(float(sys.argv[2])) if len(sys.argv) > 2 else 10**5
NBM = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
t0 = time.time()

def D_exact(Y):
    r = int(np.sqrt(Y));
    while r*r > Y: r -= 1
    while (r+1)*(r+1) <= Y: r += 1
    a = np.arange(1, r+1, dtype=np.int64)
    return int(2*np.sum(Y//a) - r*r)

def primes_upto(n):
    s = np.ones(n+1, dtype=bool); s[:2] = False
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]

def d_window(Y0, L):
    """d(n) for n in (Y0, Y0+L]."""
    n0 = Y0 + 1
    lim = int((Y0 + L)**0.5) + 1
    rem = np.arange(n0, n0 + L, dtype=np.int64)
    d = np.ones(L, dtype=np.int64)
    for p in primes_upto(lim):
        p = int(p)
        start = (-n0) % p
        idx = np.arange(start, L, p)
        if idx.size == 0: continue
        e = np.ones(idx.size, dtype=np.int64)
        rem[idx] //= p
        pk = p
        while True:
            m = (rem[idx] % p == 0)
            if not m.any(): break
            rem[idx[m]] //= p
            e[m] += 1
        d[idx] *= (e + 1)
    d[rem > 1] *= 2
    return d

d = d_window(Y0, L)
D0 = D_exact(Y0)
D = D0 + np.cumsum(d)              # D(Y) for Y = Y0+1 .. Y0+L
# D(Y) mod 2 is trivial (= floor(sqrt Y) mod 2, since d(n) is odd iff n is a square).
# The object is the half count Dh(Y) = sum_{a<=sqrt Y} floor(Y/a) = (D(Y) + floor(sqrt Y)^2)/2, i.e. D(Y) mod 4.
Yv = np.arange(Y0+1, Y0+L+1, dtype=np.int64)
rt = np.floor(np.sqrt(Yv.astype(np.float64))).astype(np.int64)
rt[(rt+1)*(rt+1) <= Yv] += 1; rt[rt*rt > Yv] -= 1
Dh = (D + rt*rt)//2
bits = (Dh & 1).astype(np.int8)
out0 = {'D_mod2_equals_sqrt_parity': int(np.all((D & 1) == (rt & 1)))}
# sanity: exact D at a few points
chk = [int(D[k-1] == D_exact(Y0 + k)) for k in (1, 7, L//3, L)]
x = 1 - 2*bits.astype(np.float64)   # +-1
out = {**out0, 'Y0': Y0, 'L': L, 'checks_exact': chk, 'mean_bit': float(bits.mean())}
# autocorrelation at small lags
ac = [float(np.mean(x[:-k]*x[k:])) for k in range(1, 201)]
out['autocorr_max_abs_lag1_200'] = float(np.max(np.abs(ac)))
out['autocorr_lags1_5'] = ac[:5]
out['autocorr_sd_expected'] = float(1/np.sqrt(L))
# runs
ch = np.nonzero(np.diff(bits))[0]
runs = np.diff(np.concatenate(([0], ch+1, [L])))
out['n_runs'] = int(runs.size); out['n_runs_expected'] = float(L/2); out['max_run'] = int(runs.max())
out['max_run_expected_log2L'] = float(np.log2(L))
# FFT spectrum
F = np.fft.rfft(x); P = (np.abs(F)**2)/L
P = P[1:]
out['spec_max'] = float(P.max()); out['spec_max_expected_lnN'] = float(np.log(P.size) + 0.577)
out['spec_mean'] = float(P.mean())
out['spec_frac_above_3'] = float(np.mean(P > 3)); out['spec_frac_above_3_expected'] = float(np.exp(-3))
# d_half parity structure: d_half(n) odd <=> (n non-square, exactly one odd exponent, it is 1 mod 4) or (square with d==1 mod 4)
# check on the window: d_half = (d + issq)/2
n = np.arange(Y0+1, Y0+L+1, dtype=np.int64)
r = np.floor(np.sqrt(n.astype(np.float64))).astype(np.int64)
issq = (r*r == n) | ((r+1)*(r+1) == n)
dh = (d + issq)//2
out['frac_dhalf_odd'] = float(np.mean(dh & 1))
out['time_s'] = time.time() - t0
# Berlekamp-Massey over GF(2) on the first NBM bits (numpy, O(N^2) bit ops)
def bm(s):
    N = len(s); C = np.zeros(N+1, dtype=np.int8); B = np.zeros(N+1, dtype=np.int8)
    C[0] = B[0] = 1; Lc = 0; m = 1; b = 1
    for i in range(N):
        dsc = (s[i] + int(np.dot(C[1:Lc+1].astype(np.int64), s[i-Lc:i][::-1].astype(np.int64)))) & 1 if Lc > 0 else s[i]
        if dsc == 0: m += 1
        elif 2*Lc <= i:
            T = C.copy(); C[m:] ^= B[:N+1-m]; Lc = i + 1 - Lc; B = T; m = 1
        else:
            C[m:] ^= B[:N+1-m]; m += 1
    return Lc
t1 = time.time()
Lc = bm(bits[:NBM].astype(np.int64)); Lf = bm(((dh & 1)[:NBM]).astype(np.int64))
out['bm_bits'] = NBM; out['bm_linear_complexity'] = int(Lc); out['bm_flips_linear_complexity'] = int(Lf); out['bm_expected'] = NBM/2
# flip sequence f(n) = d_half(n) mod 2: spectrum and autocorrelation
xf = (dh & 1).astype(np.float64); xf -= xf.mean()
Pf = (np.abs(np.fft.rfft(xf))**2)/(L*np.var(xf)); Pf = Pf[1:]
out['flip_spec_max'] = float(Pf.max()); out['flip_spec_frac_above_3'] = float(np.mean(Pf > 3))
acf = [float(np.mean(xf[:-k]*xf[k:])/np.var(xf)) for k in range(1, 13)]
out['flip_autocorr_lags1_12'] = acf
out['flip_density_pred_zeta2_over_lnY'] = float(1.6449/np.log(Y0))
out['bm_time_s'] = time.time() - t1
print(json.dumps(out, indent=1))
json.dump(out, open(f'parity_seq_{Y0}.json', 'w'), indent=1)
