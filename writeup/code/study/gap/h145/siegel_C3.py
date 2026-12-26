# gapH145: C = int_0^T P_empty(t) dt, analytic on [0, t2], Gauss-Legendre on [t2, T] (E2, E3 supported on t >= t2).
import numpy as np, json, sys, time, warnings
from scipy import integrate
import siegel_C as S
warnings.filterwarnings("ignore")
PI2 = np.pi ** 2
T = (3 / 2) ** (2 / 3); smax = 1.0; t2 = 1.0  # max det over B1 x B1 is 1 (v=(1,0), w=(0,1)); E2, E3 vanish for t < 1
C1 = t2 - (16 / (5 * PI2)) * t2 ** 2.5
def integrand(t):
    s = t ** (-1.5)
    return 1 - (8 / PI2) * t ** 1.5 + (3 / (2 * PI2)) * t ** 1.5 * S.G2(s) - (1 / (2 * PI2)) * t ** 1.5 * S.G3(s)
out = {}
for n in [int(a) for a in sys.argv[1:]]:
    t0 = time.time()
    xs, ws = np.polynomial.legendre.leggauss(n)
    ts = 0.5 * (T - t2) * xs + 0.5 * (T + t2)
    vals = np.array([integrand(t) for t in ts])
    C2 = 0.5 * (T - t2) * np.dot(ws, vals)
    out[n] = dict(C=C1 + C2, C2=C2, secs=time.time() - t0, Pmin=float(vals.min()))
    print(n, out[n], flush=True)
I = 2.712521697793; cp = 2 ** (4 / 3) * I / PI2
res = dict(T=T, t2=t2, smax=smax, C1=C1, cprime_from_I=cp, runs=out, P_T=integrand(T * (1 - 1e-9)))
print(json.dumps(res, indent=1)); json.dump(res, open("siegel_C3.json", "w"), indent=1)
