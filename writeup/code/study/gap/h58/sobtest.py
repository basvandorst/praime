import numpy as np, qmc
from scipy.stats import qmc as sq
mu = 1.0; L = 15
ps = []
for s in range(8):
    f, c, j, n = qmc.run(mu, 2**L, 100 + s); ps.append(f.mean())
print("Sobol 2^15 x8:", np.round(ps, 4), "mean", np.mean(ps), "sd", np.std(ps, ddof=1))
class FakeSobol:
    def __init__(self, d, scramble, seed): self.rng = np.random.default_rng(seed)
    def random(self, n): return self.rng.uniform(size=(n, 7))
qmc.qmc.Sobol = FakeSobol
ps = []
for s in range(8):
    f, c, j, n = qmc.run(mu, 2**L, 200 + s); ps.append(f.mean())
print("MC    2^15 x8:", np.round(ps, 4), "mean", np.mean(ps), "sd", np.std(ps, ddof=1))
