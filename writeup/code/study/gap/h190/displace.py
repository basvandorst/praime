import numpy as np, json
from mpmath import mp, mpf, findroot
mp.dps = 40
Y = mpf(10)**12; X = mpf(10)**6; eps = mpf('0.25')
gamma = Y/X**3; K0 = mpf('1.1447')*gamma**(-mpf(1)/3); rho = mpf('0.6925')*gamma**(mpf(1)/3)
N = 1/(eps*rho); Np = mpf('1.5')*K0*N
out = {'K0': float(K0), 'N': float(N), 'Np': float(Np)}
res = []
for h in range(1, 6):
    # nu with x0 = sqrt(hY/nu) in (X, 2X]: nu in [hY/(4X^2), hY/X^2) = [h/4, h)
    nus = [nu for nu in range(1, 5*h) if X < mp.sqrt(h*Y/nu) <= 2*X]
    for nu in nus:
        x0 = mp.sqrt(h*Y/nu)
        g2_0 = 2*h*Y/x0**3
        g3_0 = 6*h*Y/x0**4
        for frac in (-0.25, -0.1, -0.03, 0.03, 0.1, 0.25):
            R = int(frac*Np)
            f = lambda x: h*Y/x**2 + 2*R*Y/x**3 - nu
            xr = findroot(f, x0 + mpf(R)/h)
            dx = xr - x0
            e = mpf(R)/(h*x0)
            g2 = 2*h*Y/xr**3 + 6*R*Y/xr**4
            g3 = 6*h*Y/xr**4 + 24*R*Y/xr**5
            res.append(dict(h=h, nu=nu, R=R, e=float(e), dx=float(dx), Roverh=float(mpf(R)/h),
                            relerr=float(abs(dx - mpf(R)/h)/abs(mpf(R)/h)),
                            dg2=float(g2/g2_0 - 1), dg3=float(g3/g3_0 - 1)))
# fits
es = np.array([r['e'] for r in res]); d2 = np.array([r['dg2'] for r in res]); d3 = np.array([r['dg3'] for r in res])
A = np.vstack([es, es**2]).T
c2 = np.linalg.lstsq(A, d2, rcond=None)[0]; c3 = np.linalg.lstsq(A, d3, rcond=None)[0]
out['n'] = len(res); out['max_relerr_dx'] = float(max(r['relerr'] for r in res))
out['fit_g2'] = dict(c1=float(c2[0]), c2=float(c2[1])); out['fit_g3'] = dict(c1=float(c3[0]), c2=float(c3[1]))
out['max_e'] = float(es.max()); out['samples'] = res[:6]
print(json.dumps({k: v for k, v in out.items() if k != 'samples'}, indent=1))
json.dump(out, open('displace.json', 'w'), indent=1)
