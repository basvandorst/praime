import numpy as np
from numpy.polynomial.legendre import leggauss
x, w = leggauss(200)
def E_phi(lam, phi):
    w0 = 2*np.sqrt(2*phi/lam)
    return w0-1 if phi >= lam/8 else (1-w0)*(2*np.sqrt(2*(1+phi)/lam)-1)
def E(lam):
    b = sorted({0.0,1.0} | ({lam/8} if lam < 8 else set())); t = 0
    for a, c in zip(b[:-1], b[1:]):
        ph = (c-a)/2*x+(a+c)/2; ww=(c-a)/2*w
        t += sum(wt*E_phi(lam,p) for p,wt in zip(ph,ww))
    return t
dl = 0.05; lams = np.exp(np.arange(np.log(1e-4), np.log(500), dl))
lam8 = lams[lams <= 8]
S = sum(l**(2/3)*E(l)*dl for l in lam8)
l0 = lams[0]; head = E(l0)*np.sqrt(l0)*6*l0**(1/6)
print('Riemann sum lam in [1e-4, 8]:', S, ' head (ib_mc2 formula):', head, ' E(l0)*sqrt(l0) =', E(l0)*np.sqrt(l0))
# accurate integral on [1e-4, 8] by GL in log lambda per octave
tot = 0
a = 1e-4
while a < 8:
    b = min(2*a, 8); la, lb = np.log(a), np.log(b)
    tt = (lb-la)/2*x + (la+lb)/2; ww = (lb-la)/2*w
    tot += sum(wt*np.exp(t)**(2/3)*E(np.exp(t)) for t, wt in zip(tt, ww)); a = b
print('GL integral [1e-4, 8]:', tot, ' exact head int_0^1e-4 (c=4sqrt2/3): ', 6*(4*np.sqrt(2)/3)*(1e-4)**(1/6) - 1.5*(1e-4)**(2/3))
