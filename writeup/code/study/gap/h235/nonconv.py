"""h235 P7/Q6: the cost of gluing, i.e. what a single shear loses on a stretch of length L.

A single shear replaces the hyperbola by its tangent (the shear is linear, so it cannot change f'' = 2Y/x^3).
Measure, for forced stretches of length L at the top octave, the error of the single-shear model against the
true sum of floor(Y/x):  err(L) = | sum_{x in stretch} floor(Y/x) - sum_{x in stretch} floor(T(x)) |,
T the tangent at the stretch's midpoint.  Exact integer arithmetic for floor(Y/x); the tangent is evaluated
in float (its own rounding is 1e-6 of a unit at these sizes, checked).
Prediction: err ~ gamma L^3 / 6 (the integral of the quadratic remainder), exponent 3 in L.
"""
import json
import sys
import numpy as np


def err_at(Y, x0, L):
    x = np.arange(x0, x0 + L, dtype=np.int64)
    true = (Y // x).sum()
    xm = x0 + (L - 1) / 2.0
    # tangent to Y/x at the midpoint
    T = Y / xm - (Y / xm ** 2) * (x.astype(np.float64) - xm)
    model = np.floor(T).sum()
    g = Y / xm ** 3
    return float(abs(true - model)), float(g), float(g * L ** 3 / 6.0)


def run(Y, Ls, nrep, seed):
    rng = np.random.default_rng(seed)
    X = int(np.sqrt(Y) / 2)
    out = {}
    for L in Ls:
        errs = []
        preds = []
        for _ in range(nrep):
            x0 = int(rng.integers(X + 1, 2 * X - L))
            e, g, p = err_at(Y, x0, L)
            errs.append(e); preds.append(p)
        errs = np.array(errs); preds = np.array(preds)
        out[L] = {"median_err": float(np.median(errs)), "mean_err": float(errs.mean()),
                  "se_err": float(errs.std(ddof=1) / np.sqrt(nrep)),
                  "median_pred": float(np.median(preds)),
                  "ratio_median": float(np.median(errs) / np.median(preds))}
    return out


if __name__ == "__main__":
    Y = int(float(sys.argv[1]))
    Ls = [8, 16, 32, 64, 128, 256, 512]
    res = run(Y, Ls, 200, 7001)
    ls = np.array([L for L in Ls if L >= 64], dtype=float)
    ys = np.array([res[int(L)]["median_err"] for L in ls])
    sl = np.polyfit(np.log(ls), np.log(ys), 1)[0]
    res["_exponent_L_ge_64"] = float(sl)
    res["_Y"] = Y
    print(json.dumps({str(k): v for k, v in res.items()}, indent=1))
    json.dump(res, open("nc_%d.json" % int(np.log10(Y)), "w"), indent=1)
