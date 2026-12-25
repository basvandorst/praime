import numpy as np
from numpy.polynomial.legendre import leggauss
rng = np.random.default_rng(1)
def mc(lam, n=400000):
    phi = rng.random(n); th = rng.random(n); s = rng.random(n)
    alive = np.ones(n, bool); first = np.zeros(n, int); m = 0
    while alive.any():
        W = 2*np.sqrt(2*(m+phi)/lam)
        d = np.abs(((th + m*s) % 1.0 + 0.5) % 1.0 - 0.5)
        cnt = np.where(d < W/2, np.floor(W/2 - d) + np.floor(W/2 + d) + 1, 0).astype(int)
        hit = alive & (cnt > 0); first[hit] = cnt[hit]; alive &= ~hit; m += 1
    st = np.maximum(first-1, 0)
    return st.mean(), st.std()/np.sqrt(n), (first>=2).mean()
def E_phi(lam, phi):
    w0 = 2*np.sqrt(2*phi/lam)
    return w0-1 if phi >= lam/8 else (1-w0)*(2*np.sqrt(2*(1+phi)/lam)-1)
x, w = leggauss(200)
def E(lam):
    b = sorted({0.0,1.0} | ({lam/8} if lam < 8 else set()))
    t = 0
    for a, c in zip(b[:-1], b[1:]):
        ph = (c-a)/2*x+(a+c)/2; ww=(c-a)/2*w
        t += sum(wt*E_phi(lam,p) for p,wt in zip(ph,ww))
    return t
for lam in (0.01, 0.1, 0.5, 1, 2, 4, 7, 8, 16):
    m, se, pe = mc(lam); print(lam, 'MC E', round(m,4), '+-', round(se,4), 'closed', round(E(lam),4) if lam<=8 else None, 'MC Pedge', round(pe,4))
