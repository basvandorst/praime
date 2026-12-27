# h240: the K_0 wall, measured independently, and the majorant floor.
import numpy as np, json, sys
from fractions import Fraction

def delta_grid(gamma, M):
    """delta(b) = min_{k<=3K0}(k^2 gamma + ||k b||) on M grid points of [0,1)."""
    K0 = 1.1447*gamma**(-1.0/3)
    kmax = int(3*K0)
    b = np.arange(M, dtype=np.float64)/M
    out = np.full(M, np.inf)
    for k in range(1, kmax+1):
        t = k*b
        out = np.minimum(out, k*k*gamma + np.abs(t - np.round(t)))
    return K0, kmax, b, out

res = {}
for gamma, M in ((1e-4, 1<<22), (1e-6, 1<<22)):
    K0, kmax, b, d = delta_grid(gamma, M)
    dmax, dmean = d.max(), d.mean()
    # Phi_1 and its Wiener norm, by FFT (delta is even, so coefficients are real up to the phase)
    Phi = (np.exp(-2j*np.pi*d) - 1.0)/(2j*np.pi)
    c = np.fft.fft(Phi)/M
    l1 = np.abs(c).sum()
    # the same for delta itself
    cd = np.fft.fft(d)/M
    l1d = np.abs(cd).sum()
    res[f"{gamma:.0e}"] = dict(K0=K0, kmax=kmax, dmax=dmax, dmean=dmean,
        dmax_K0=dmax*K0, dmean_K0=dmean*K0, l1_Phi1=l1, l1_delta=l1d,
        sup_Phi1=float(np.abs(Phi).max()), ratio_Phi=l1/float(np.abs(Phi).max()),
        ratio_over_delta=l1/dmean, inv_dmean_over_K0=1.0/(dmean*K0))
    del b, d, Phi, c, cd
print(json.dumps(res, indent=1))
json.dump(res, open('/home/bas/praime/writeup/code/study/gap/h240/wall.json','w'), indent=1)
