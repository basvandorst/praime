import numpy as np, qmc, mc44
rng = np.random.default_rng(11)
N = 20000; mu = 1.0
U = rng.uniform(size=(N, 7))
x, y = qmc.haar_from_uniform(U[:, 0], U[:, 1])
# mine (slow path forced) and fast path
qmc.YMAX = 64.0
import types
def run_fixed(U, mu):
    # replicate qmc.run but with given U
    N = len(U); x, y = qmc.haar_from_uniform(U[:, 0], U[:, 1])
    t0, t1, g0, g1, phi = U[:, 2], U[:, 3], U[:, 4], U[:, 5], U[:, 6]
    facet = np.zeros(N, bool); cnt = np.zeros(N, int)
    for i in range(N):
        sy = np.sqrt(y[i]); j = 0
        b1 = np.array([1 / sy, 0.0]); b2 = np.array([x[i] / sy, sy])
        while True:
            R = np.sqrt(2 * (j + phi[i]) * mu)
            tau = ((t0[i] + j * g0[i]) % 1) * b1 + ((t1[i] + j * g1[i]) % 1) * b2
            P = mc44.points_in_disc(b1, b2, tau, R)
            if len(P) > 0:
                k = mc44.hull_vertex_count(P) if len(P) >= 3 else len(P)
                facet[i] = k >= 3; cnt[i] = len(P); break
            j += 1
    return facet, cnt
f44, c44 = run_fixed(U, mu)
# my code on the same U: monkeypatch Sobol
class FakeSobol:
    def __init__(self, d, scramble, seed): pass
    def random(self, n): return U[:n]
qmc.qmc.Sobol = FakeSobol
fm, cm, jm, ns = qmc.run(mu, N, 0)
print("facet mismatches", (f44 != fm).sum(), "count mismatches", (c44 != cm).sum(), "P44", f44.mean(), "Pmine", fm.mean())
bad = np.where(f44 != fm)[0][:5]
for i in bad: print(i, x[i], y[i], f44[i], fm[i], c44[i], cm[i])
