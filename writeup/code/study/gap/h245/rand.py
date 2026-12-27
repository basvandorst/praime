"""C3: exact-integer points per piece at RANDOM x0 (the main grid used round x0, some of
which divide Y and so are adversarial for this clause)."""
import json, random
import numpy as np
from mine import piece, n_exc
random.seed(20261227)
rows = []
for Y, lo, hi in [(10**8, 2000, 10000), (10**10, 12000, 100000), (10**12, 120000, 1000000)]:
    nint, nex, ls = [], [], []
    for _ in range(30):
        x0 = random.randrange(lo, hi)
        p = piece(Y, x0)
        if p["l"] < 8:
            continue
        M = max(2, int(np.log(p["l"])**2))
        nint.append(p["n_int"]); ls.append(p["l"])
        nex.append(n_exc(p["dist"], p["D"], 1, M))
    rows.append(dict(Y=Y, n=len(nint), mean_n_int=float(np.mean(nint)),
                     max_n_int=int(max(nint)), mean_n_exc=float(np.mean(nex)),
                     mean_l=float(np.mean(ls)), frac_zero=float(np.mean([x == 0 for x in nint]))))
    print("Y=%.0e  pieces=%d  mean n_int=%.3f (max %d, frac zero %.2f)  mean n_exc(1/ln^2 l)=%.1f  mean l=%.0f"
          % (Y, rows[-1]["n"], rows[-1]["mean_n_int"], rows[-1]["max_n_int"],
             rows[-1]["frac_zero"], rows[-1]["mean_n_exc"], rows[-1]["mean_l"]), flush=True)
json.dump(rows, open("rand.json", "w"))
