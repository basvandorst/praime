"""C_var = (2/pi^2) int lambda^(-1/3) P(1-P) dlambda from h42's exact P_edge table (Gauss nodes per octave) + exact [0,2] + tail."""
import json, numpy as np
from numpy.polynomial.legendre import leggauss
d = json.load(open('/home/bas/praime/writeup/code/study/gap/h42/pedge_I_Ns16384_nphi32_nlam24_L512.json'))
rows = np.array(d['rows']); nlam = d['nlam']; lmax = d['lmax']
x, w = leggauss(nlam)
# exact on [0,2]: P = 1 - lam/4 -> P(1-P) = lam/4 - lam^2/16
J0 = 0.25*(3/5)*2**(5/3) - (1/16)*(3/8)*2**(8/3)
I0 = d['I0']
J = J0; I = I0; a = 2.0; k = 0
while a < lmax:
    b = min(2*a, lmax); la, lb = np.log(a), np.log(b); ww = (lb-la)/2*w
    lam = rows[k:k+nlam,0]; P = rows[k:k+nlam,1]
    J += np.sum(ww * lam**(2/3) * P*(1-P)); I += np.sum(ww*lam**(2/3)*P)
    k += nlam; a = b
# tail beyond lmax: P ~ 8/(3 lam^2): int lam^(-1/3) P = 2 lmax^(-4/3); P(1-P) same to leading order
tail = 2*lmax**(-4/3)
I += tail; J += tail
Cv = 2*I/np.pi**2; Cvar = 2*J/np.pi**2
print(f"I={I:.6f} (h42: 2.712520)  J={J:.6f}  C_v={Cv:.5f}  C_var={Cvar:.5f}  C_var/C_v={Cvar/Cv:.5f}  sqrt={np.sqrt(Cvar/Cv):.5f}")
print(f"J0 (lam<=2) = {J0:.6f}, tail = {tail:.6f}")
json.dump(dict(I=I,J=J,Cv=Cv,Cvar=Cvar,ratio=Cvar/Cv), open('cvar.json','w'), indent=1)
