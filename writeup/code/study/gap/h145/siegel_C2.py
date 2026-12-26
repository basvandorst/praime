# gapH145: refined C = int_0^T P_empty(t) dt with the exact support of E2, E3: det(v,w) <= 4/(3 sqrt 3) on B1 x B1.
import numpy as np, json, warnings
from scipy import integrate
import siegel_C as S
warnings.filterwarnings("ignore")
PI2 = np.pi ** 2
T = (3 / 2) ** (2 / 3)
smax = 4 / (3 * np.sqrt(3))          # max det over B1 x B1 (attained at v=(a,1-a^2), w=(-a,1-a^2), a=1/sqrt3)
t2 = smax ** (-2 / 3)                 # E2, E3 vanish for t < t2
C1 = t2 - (16 / (5 * PI2)) * t2 ** 2.5
def integrand(t):
    s = t ** (-1.5)
    return 1 - (8 / PI2) * t ** 1.5 + (3 / (2 * PI2)) * t ** 1.5 * S.G2(s) - (1 / (2 * PI2)) * t ** 1.5 * S.G3(s)
C2, err = integrate.quad(integrand, t2, T, epsabs=1e-10, epsrel=1e-10, limit=400)
C = C1 + C2
I = 2.712521697793
cp = 2 ** (4 / 3) * I / PI2
# brute-force check of G2 at one s against a Monte-Carlo-free grid (density of det for uniform pairs in B1)
def G2_grid(s, n=400):
    us = (np.arange(n) + 0.5) / n * 2 - 1
    U1, U2 = np.meshgrid(us, us, indexing="ij")
    A1 = 1 - U1 ** 2; A2 = 1 - U2 ** 2
    L1 = 2 * np.abs(U1) * A2; L2 = 2 * np.abs(U2) * A1
    lo = np.maximum(-L1 / 2, s - L2 / 2); hi = np.minimum(L1 / 2, s + L2 / 2)
    ov = np.maximum(0, hi - lo)
    return (ov / (np.abs(U1) * np.abs(U2))).sum() * (2 / n) ** 2
s0 = (1.25) ** (-1.5)
res = dict(T=T, t2=t2, smax=smax, C1=C1, C2=C2, quad_err=err, C=C, cprime_from_I=cp, diff=C - cp,
           G2_dblquad_at_t1p25=S.G2(s0), G2_grid400=G2_grid(s0, 400), G2_grid1600=G2_grid(s0, 1600),
           P_T_minus=integrand(T * (1 - 1e-9)), P_t2=integrand(t2 * (1 + 1e-9)))
print(json.dumps(res, indent=1)); json.dump(res, open("siegel_C2.json", "w"), indent=1)
