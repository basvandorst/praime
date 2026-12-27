"""Median V(beta,n) over the band's beta-density, six decade steps. Section 346.

Same beta sample at every n, so consecutive-decade slopes are paired.
Band sampling: x uniform at random on (X, 2X], NOT tiled from X+1.
"""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from vlib import V_float, max_a_upto

SEED = 20261227301
NS = [10, 10**2, 10**3, 10**4, 10**5, 10**6, 10**7]
NB = {10: 2000, 10**2: 2000, 10**3: 2000, 10**4: 2000,
      10**5: 2000, 10**6: 2000, 10**7: 500}


def boot_median(v, reps=400, rng=None):
    v = np.asarray(v, dtype=np.float64)
    m = np.median(v)
    idx = rng.integers(0, len(v), size=(reps, len(v)))
    bm = np.median(v[idx], axis=1)
    return m, float(bm.std())


def run(Y, label, ns=NS):
    X = int(math.isqrt(Y))
    rng = np.random.default_rng(SEED)
    xs = rng.integers(X + 1, 2 * X + 1, size=max(NB.values()))
    res = {}
    for n in ns:
        nb = NB[n]
        t0 = time.time()
        vals = np.array([V_float(Y, int(x), n) for x in xs[:nb]])
        m, se = boot_median(vals, rng=np.random.default_rng(SEED + n))
        res[n] = {"median": m, "se": se, "mean": float(vals.mean()),
                  "nbeta": nb, "secs": round(time.time() - t0, 1)}
        print("  %s n=%-9d median V=%9.4f +- %.4f   mean V=%12.2f   mean/med=%8.2f  (%ss)"
              % (label, n, m, se, vals.mean(), vals.mean() / m, res[n]["secs"]))
    return res, xs


def slopes(res, ns):
    out = []
    for i in range(len(ns) - 1):
        n1, n2 = ns[i], ns[i + 1]
        m1, m2 = res[n1]["median"], res[n2]["median"]
        s = math.log(m2 / m1) / math.log(n2 / n1)
        # propagate the bootstrap errors
        ds = math.hypot(res[n1]["se"] / m1, res[n2]["se"] / m2) / math.log(n2 / n1)
        # the a implied if median V = C (ln n)^a on this pair
        a = math.log(m2 / m1) / math.log(math.log(n2) / math.log(n1))
        # what a = 2 would predict for this pair
        s_pred = 2 * math.log(math.log(n2) / math.log(n1)) / math.log(n2 / n1)
        out.append({"n1": n1, "n2": n2, "slope": s, "slope_se": ds,
                    "a_implied": a, "slope_if_a2": s_pred})
    return out


if __name__ == "__main__":
    allout = {}
    Y = 10**13
    print("MAIN  Y = 10^13  (X = %d)" % math.isqrt(Y))
    res, xs = run(Y, "1e13")
    allout["main"] = {"Y": Y, "res": {str(k): v for k, v in res.items()},
                      "slopes": slopes(res, NS)}
    print("\n  decade slopes of median V (registered P2: strictly falling):")
    for s in allout["main"]["slopes"]:
        print("    %-8d -> %-9d  s = %.4f +- %.4f    a_implied = %.3f   (s if a=2: %.3f)"
              % (s["n1"], s["n2"], s["slope"], s["slope_se"], s["a_implied"], s["slope_if_a2"]))

    # control: a random non-power-of-ten Y of the same size, seed-chosen
    rng = np.random.default_rng(SEED + 1)
    Yc = int(rng.integers(2 * 10**13, 9 * 10**13))
    if math.isqrt(Yc) ** 2 == Yc:
        Yc += 1
    print("\nCONTROL  Y = %d  (non-power-of-ten, non-square)" % Yc)
    resc, _ = run(Yc, "ctrl", ns=NS[:-1])
    allout["control"] = {"Y": Yc, "res": {str(k): v for k, v in resc.items()},
                         "slopes": slopes(resc, NS[:-1])}
    print("\n  control decade slopes:")
    for s in allout["control"]["slopes"]:
        print("    %-8d -> %-9d  s = %.4f +- %.4f    a_implied = %.3f"
              % (s["n1"], s["n2"], s["slope"], s["slope_se"], s["a_implied"]))

    json.dump(allout, open("median.json", "w"), indent=1)
