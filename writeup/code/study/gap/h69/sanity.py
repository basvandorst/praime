"""Independent union-of-arcs indicator: P_edge(lam) by Monte Carlo, checks 1 - lam/4 and 4/lam, 8/(3 lam^2).
Convention (h30/h42): line m = 0,1,...; W_m = 2 sqrt(2(m+phi)/lam); theta_m = theta_0 + m s mod 1;
points on line m at theta_m + k; line m nonempty iff ||theta_m|| < W_m/2, >= 2 points iff 1 - ||theta_m|| < W_m/2.
Edge iff first nonempty line has >= 2 points.  Also checks the increment bound W_{j+1}-W_j <= 4/lam at j+phi >= lam/8.
"""
import numpy as np, json, sys
rng = np.random.default_rng(12345)
def pedge_mc(lam, n=100000):
    phi = rng.random(n); th0 = rng.random(n); s = rng.random(n)
    done = np.zeros(n, bool); edge = np.zeros(n, bool)
    m = 0
    while not done.all():
        W = 2*np.sqrt(2*(m+phi)/lam)
        th = (th0 + m*s) % 1.0
        d = np.minimum(th, 1-th)
        nonempty = d < W/2
        two = (1-d) < W/2
        new = nonempty & ~done
        edge[new] = two[new]
        done |= nonempty
        m += 1
        if m > 10*lam + 50: break
    return edge.mean(), np.sqrt(edge.mean()*(1-edge.mean())/n)
out = {}
for lam in [0.5,1,2,3,5,8,16,32]:
    p, se = pedge_mc(lam)
    out[lam] = dict(P=p, se=se, law_1_minus=1-lam/4 if lam<=2 else None, bound_4_over=4/lam, asym=8/(3*lam**2))
    print(f"lam={lam:5}: P={p:.5f} +- {se:.5f}  1-lam/4={1-lam/4 if lam<=2 else float('nan'):.4f}  4/lam={4/lam:.4f}  8/(3lam^2)={8/(3*lam**2):.5f}")
# increment bound check: max over (j,phi) with j+phi >= lam/8 of (W_{j+1}-W_j) * lam / 4
worst = 0
for lam in np.linspace(0.1, 200, 2000):
    for phi in np.linspace(0,1,101):
        j0 = max(0, int(np.ceil(lam/8 - phi)))
        for j in range(j0, j0+3):
            if j+phi < lam/8: continue
            inc = 2*np.sqrt(2/lam)*(np.sqrt(j+1+phi)-np.sqrt(j+phi))
            worst = max(worst, inc*lam/4)
print("max over (lam,phi,j>=lam/8-phi) of (W_{j+1}-W_j)/(4/lam) =", worst)
# first line with W>=1: W_{j1} <= 1 + 4/lam ? check W_{j1} - 1 <= 4/lam
worst2 = 0
for lam in np.linspace(0.1, 200, 2000):
    for phi in np.linspace(0,1,101):
        j1 = max(0, int(np.ceil(lam/8 - phi)))
        W = 2*np.sqrt(2*(j1+phi)/lam)
        worst2 = max(worst2, (W-1)*lam/4)
print("max of (W_{j1}-1)/(4/lam) =", worst2)
json.dump({str(k):v for k,v in out.items()}, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH69/sanity.json','w'), indent=1)
