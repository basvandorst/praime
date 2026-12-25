import qmc, numpy as np
for mu in [0.3, 1.0, 5.0]:
    qmc.YMAX = 64.0; f1, c1, j1, _ = qmc.run(mu, 2**12, 7)
    qmc.YMAX = 0.5;  f2, c2, j2, _ = qmc.run(mu, 2**12, 7)
    print(mu, "facet mismatches", (f1 != f2).sum(), "count mismatches", (c1 != c2).sum(), "j mismatches", (j1 != j2).sum(), "P", f1.mean())
