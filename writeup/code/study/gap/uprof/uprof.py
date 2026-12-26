import numpy as np, json, sys, time
from math import gcd

def divisors_count(n):
    d = np.ones(n + 1, dtype=np.int32)
    d[0] = 0
    for k in range(2, n + 1):
        d[k::k] += 1
    return d

out = {}
M = 1 << 22
b = (np.arange(M, dtype=np.float64) + 0.5) / M
for gamma in [1e-4, 1e-6]:
    K0 = 1.1447 * gamma ** (-1 / 3)
    W = int(3 * K0) + 1
    a = np.full(M, np.inf)
    for k in range(1, W + 1):
        kb = k * b
        dist = np.abs(kb - np.rint(kb))
        a = np.minimum(a, k * k * gamma + dist)
    a = 1.0 - a
    res = {'K0': K0, 'W': W}
    Rmax = 1 << 21
    dR = divisors_count(int(K0 ** 2) + 2)
    for h in [1, 2, 5]:
        f = np.exp(-2j * np.pi * h * a)
        F = np.fft.fft(f) / M
        u = np.abs(F[:Rmax]) / (2 * np.pi * h)
        S = np.cumsum(u)
        Rs = np.arange(Rmax)
        rec = {}
        rec['S_all'] = float(S[-1])
        rec['S_all_over_K0'] = float(S[-1] / K0)
        for T in [int(K0), int(K0 ** 1.5), int(K0 ** 2), int(2 * K0 ** 3)]:
            T = min(T, Rmax - 1)
            rec['S(%d)' % T] = float(S[T])
        # P2 fit exponent between K0 and K0^2
        T1, T2 = int(K0), int(K0 ** 2)
        rec['P2_exponent'] = float(np.log(S[T2] / S[T1]) / np.log(T2 / T1))
        if h == 1:
            R = np.arange(2, int(K0 ** 2) + 1)
            model = dR[R] / np.sqrt(R * K0)
            ratio = u[R] / model
            rec['P1_median_ratio'] = float(np.median(ratio))
            rec['P1_q10_q90'] = [float(np.quantile(ratio, .1)), float(np.quantile(ratio, .9))]
            Rk = np.arange(int(K0), int(K0 ** 2) + 1)
            c = np.corrcoef(np.log(u[Rk] + 1e-30), np.log(dR[Rk]))[0, 1]
            rec['P1_corr_log_u_log_d'] = float(c)
            # top 12 R by u
            top = np.argsort(u[1:int(K0 ** 2)])[::-1][:12] + 1
            rec['top_R'] = [(int(r), float(u[r]), int(dR[r])) for r in top]
            # mass on small h/gamma window: sum_{R <= sqrt(h/gamma)} for h=1
            for hh in [1, 4, 16, 64]:
                T = int(np.sqrt(hh / gamma))
                rec['smallR_mass_h%d' % hh] = float(S[min(T, Rmax - 1)])
        res['h%d' % h] = rec
    res['S1_over_S2_at_K0sq'] = res['h1']['S(%d)' % min(int(K0 ** 2), Rmax - 1)] / res['h2']['S(%d)' % min(int(K0 ** 2), Rmax - 1)]
    out['gamma=%g' % gamma] = res
    print(json.dumps(res, indent=1)); sys.stdout.flush()
json.dump(out, open('uprof.json', 'w'), indent=1)
