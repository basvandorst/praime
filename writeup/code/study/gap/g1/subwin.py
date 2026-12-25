# Sub-window (interval s in [0,S)) counts need incomplete sums sum_{s<S} chi(D(s)).
# Fourier completion: how many frequencies K are needed before the truncated expansion rounds to the true value?
import numpy as np, sys
def legendre_table(p):
    t = np.zeros(p, dtype=np.int8); t[(np.arange(1, p, dtype=np.int64)**2) % p] = 1; t[t == 0] = -1; t[0] = 0; return t
rng = np.random.default_rng(3)
for p in (10007, 100003, 1000003):
    L = legendre_table(p); s = np.arange(p, dtype=np.int64)
    res = []
    for trial in range(10):
        P, Q = int(rng.integers(1, p)), int(rng.integers(p))
        D = (-4*pow(P, 3, p) - 27*((Q + s) % p)**2) % p          # disc of x^3 + P x + Q + s
        f = L[D].astype(float); F = np.fft.fft(f)
        S = int(rng.integers(p//4, 3*p//4)); true = f[:S].sum()
        k = np.fft.fftfreq(p, 1.0/p)                              # integer frequencies
        with np.errstate(divide='ignore', invalid='ignore'):
            w = np.where(k == 0, S, (1 - np.exp(-2j*np.pi*k*S/p))/(1 - np.exp(-2j*np.pi*k/p)))
        terms = (F*np.conj(w)).real/p                             # sum_k F(k) conj(what(k)) / p = true (Parseval)
        order = np.argsort(np.abs(k), kind='stable'); cs = np.cumsum(terms[order]); ks = np.abs(k[order])
        err = np.abs(cs - true); badidx = np.nonzero(err >= 0.5)[0]
        K = ks[badidx[-1]] + 1 if len(badidx) else 0
        res.append(K/p*2)                                         # share of all frequencies (|k| <= (p-1)/2)
    print("p=%d  share of frequencies needed for an exact sub-window sum: median %.3f min %.3f max %.3f"%(p, np.median(res), min(res), max(res)), flush=True)
