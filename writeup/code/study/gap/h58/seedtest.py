import numpy as np, qmc
for s in [1, 2, 3, 4, 101]:
    f, c, j, n = qmc.run(1.0, 2**17, s); print("seed", s, "P(1)=", round(f.mean(), 5), flush=True)
