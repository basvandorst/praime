"""c'(Y) for random Y uniform in [X, 2X): the dyadic average of the theorem. Also the exact-direction model at a subsample.
Usage: random_y.py X count seed"""
import sys, json
from math import isqrt, log
import numpy as np
from verts_seq import lower_hull_count

def cprime(Y):
    A = isqrt(Y); z = int(round(Y ** 0.41))
    aa = np.arange(z + 1, A + 1, dtype=np.int64)
    V = lower_hull_count(aa, Y // aa + 1)
    return V / (Y ** (1 / 3) * log(A / z)), V

if __name__ == "__main__":
    X = int(float(sys.argv[1])); count = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    rng = np.random.default_rng(seed)
    Ys = sorted(int(y) for y in rng.integers(X, 2 * X, size=count))
    rows = [(Y, *cprime(Y)) for Y in Ys]
    c = np.array([r[1] for r in rows])
    out = dict(X=X, count=count, mean_cprime=round(float(c.mean()), 4), sd=round(float(c.std()), 4), sd_rel=round(float(c.std() / c.mean()), 4),
               se_mean=round(float(c.std() / np.sqrt(count)), 4), min=round(float(c.min()), 4), max=round(float(c.max()), 4),
               quartiles=[round(float(q), 4) for q in np.quantile(c, [0.25, 0.5, 0.75])])
    json.dump(dict(rows=rows, summary=out), open(f"rand_{X}.json", "w"))
    print(json.dumps(out))
