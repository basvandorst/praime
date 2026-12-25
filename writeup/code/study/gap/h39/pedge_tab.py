"""Tabulate P_edge(lam) of the rotation-phase model (phi, theta0, s uniform, theta_j = theta0 + j s) on a log grid by MC."""
import numpy as np, json
def pedge(lam, N=400000, seed=1):
    rng = np.random.default_rng(seed)
    phi = rng.random(N); th0 = rng.random(N); s = rng.random(N)
    done = np.zeros(N, bool); edge = np.zeros(N, bool)
    for j in range(2000):
        idx = np.nonzero(~done)[0]
        if len(idx) == 0: break
        W = 2 * np.sqrt(2 * (j + phi[idx]) / lam)
        th = (th0[idx] + j * s[idx]) % 1.0
        kmin = np.floor(-W / 2 - th) + 1; kmax = np.ceil(W / 2 - th) - 1
        cnt = np.maximum(0, kmax - kmin + 1)
        hit = cnt >= 1
        done[idx[hit]] = True; edge[idx[cnt >= 2]] = True
    return float(edge.mean())
grid = np.concatenate([np.linspace(0.02, 2, 100), np.exp(np.linspace(np.log(2.05), np.log(200), 120))])
tab = [(float(l), pedge(l)) for l in grid]
json.dump(tab, open("pedge_tab.json", "w"))
lam = np.array([t[0] for t in tab]); P = np.array([t[1] for t in tab])
# I = int lam^(-1/3) P dlam (extend to 0 with P=1: int_0^0.02 lam^(-1/3) = 1.5*0.02^(2/3))
I = 1.5 * 0.02 ** (2 / 3) + np.trapezoid(lam ** (-1 / 3) * P, lam)
print(json.dumps(dict(I=I, cprime=2 ** (1 / 3) * 2 / np.pi ** 2 * I, samples=[(round(l, 3), round(p, 4)) for l, p in tab[::20]])))
