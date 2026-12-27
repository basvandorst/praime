"""Referee of Theorem SS (314). Own implementation. Exact integer counts."""
import json, math, random, sys
import numpy as np

SEED = 31415926

def tvec(Y, A):
    """t(x) = min(Y mod x, x - Y mod x) for x = 1..A, exact int64."""
    x = np.arange(1, A + 1, dtype=np.int64)
    r = Y % x
    return x, np.minimum(r, x - r)

def nd_count(x, t, M):
    return int(np.count_nonzero(M * t < x))

def shell_count(t, H):
    return int(np.count_nonzero(t <= H))

def nd_set(x, t, M):
    return x[M * t < x]

# ---------- O1 / O7: pointwise overcount ratio ----------
def overcount(Y, Ms):
    A = math.isqrt(Y); x, t = tvec(Y, A)
    out = {}
    for M in Ms:
        H = A // M                      # the section's uniform window
        nd = nd_count(x, t, M); sh = shell_count(t, H)
        pred = 1 + math.log(M / 2)
        out[M] = {"A": A, "ND": nd, "Shell": sh,
                  "ratio": sh / nd if nd else None,
                  "pred": pred,
                  "rel": (sh / nd) / pred if nd else None,
                  "ND_over_2A_M": nd / (2 * A / M)}
    return out

# ---------- O8: the exact divisor identity ----------
def divisors_upto(n, A):
    """all divisors of n that are <= A, by trial division to min(A, isqrt(n))."""
    ds = []
    lim = math.isqrt(n)
    for d in range(1, lim + 1):
        if n % d == 0:
            if d <= A: ds.append(d)
            e = n // d
            if e != d and e <= A: ds.append(e)
    return ds

def identity_check(Y, Ms):
    """|ND(Y,M)| == sum_{|n| <= A/M} #{x : x|Y+n, M|n| < x <= A}, for M >= 2."""
    A = math.isqrt(Y); x, t = tvec(Y, A)
    res = []
    for M in Ms:
        lhs = nd_count(x, t, M)
        K = A // M
        rhs = 0
        for n in range(-K, K + 1):
            N = Y + n
            if N <= 0: continue
            lo = M * abs(n)
            rhs += sum(1 for d in divisors_upto(N, A) if d > lo)
        res.append({"M": M, "lhs": lhs, "rhs": rhs, "ok": lhs == rhs, "K": K})
    return res

# ---------- O2: the balance point on the full integer grid ----------
def balance(Y):
    A = math.isqrt(Y); x, t = tvec(Y, A)
    # x in ND(Y,M) iff M < x/t  (t>0);  t=0 always in
    z = int(np.count_nonzero(t == 0))
    pos = t > 0
    ratio = np.sort((x[pos] / t[pos]).astype(np.float64))
    Mmax = int(6 * math.sqrt(2) * Y ** 0.25) + 5
    Ms = np.arange(1, Mmax + 1, dtype=np.float64)
    cnt = len(ratio) - np.searchsorted(ratio, Ms, side='right')
    cost = Ms + z + cnt
    i = int(np.argmin(cost))
    Mstar = int(Ms[i])
    Href = Y ** 0.25 / math.sqrt(2)
    # boundary branches, exact
    cost_M1 = 1 + nd_count(x, t, 1)
    cost_MA = A + nd_count(x, t, A)
    return {"Y": Y, "A": A, "Mstar": Mstar, "cost": float(cost[i]),
            "Hstar": A / Mstar, "Hstar_rel": (A / Mstar) / Href,
            "floor": 2 * math.sqrt(2) * Y ** 0.25,
            "cost_rel": float(cost[i]) / (2 * math.sqrt(2) * Y ** 0.25),
            "cost_M1": cost_M1, "cost_MA": cost_MA,
            "nmin": int(np.count_nonzero(cost == cost[i]))}

# ---------- O5/O6: gaps and dispersion, by octave in gamma = Y/x^2 ----------
def gapstats(Y, M, octaves=(1, 4, 16, 64)):
    A = math.isqrt(Y); x, t = tvec(Y, A)
    S = nd_set(x, t, M)
    out = {"M": M, "n": int(S.size)}
    if S.size > 2:
        g = np.diff(S)
        out["mean_gap"] = float(g.mean()); out["mean_rel"] = float(g.mean() / (M / 2))
        out["var_over_mean2"] = float(g.var() / g.mean() ** 2)
        out["gap1"] = int(np.count_nonzero(g == 1))
        p = 2 / M
        out["gap1_poisson"] = float((g.size) * p)   # P(gap=1) = p for geometric
        out["gap1_rel"] = out["gap1"] / out["gap1_poisson"] if out["gap1_poisson"] else None
    oc = {}
    for gam in octaves:
        # gamma = Y/x^2 in [gam, 2*gam)  ->  x in (sqrt(Y/(2gam)), sqrt(Y/gam)]
        lo = math.isqrt(Y // (2 * gam)); hi = math.isqrt(Y // gam)
        sel = S[(S > lo) & (S <= hi)]
        if sel.size > 20:
            g = np.diff(sel)
            oc[gam] = {"n": int(sel.size), "mean": float(g.mean()),
                       "vom2": float(g.var() / g.mean() ** 2)}
    out["octaves"] = oc
    return out

def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "main"
    rnd = random.Random(SEED)
    Ms = [32, 100, 316, 1000]
    report = {"seed": SEED, "which": which}
    if which == "main":
        scales = [10 ** 8, 10 ** 10]
        ys = {}
        for Yc in scales:
            ys[str(Yc)] = {"random": [rnd.randrange(Yc, 2 * Yc) for _ in range(12)],
                           "power": Yc}
    else:
        Yc = 10 ** 13
        ys = {str(Yc): {"random": [rnd.randrange(Yc, 2 * Yc) for _ in range(3)],
                        "power": Yc}}
        # NOTE: the held-out draw consumes the same generator, so it differs
        # from any main-batch Y by construction.
    oc1, bal, gp, ident = {}, {}, {}, {}
    for key, d in ys.items():
        oc1[key] = {"random": [overcount(Y, Ms) for Y in d["random"]],
                    "power": overcount(d["power"], Ms)}
        bal[key] = {"random": [balance(Y) for Y in d["random"][:8]],
                    "power": balance(d["power"])}
        gp[key] = {"random": [gapstats(Y, 32) for Y in d["random"][:4]]
                            + [gapstats(Y, 100) for Y in d["random"][:4]],
                   "power": [gapstats(d["power"], 32), gapstats(d["power"], 100)]}
        if key == str(10 ** 8):
            ident[key] = {"random": identity_check(d["random"][0], [32, 100]),
                          "power": identity_check(d["power"], [32, 100])}
        elif which != "main":
            # at 10^13 trial division is the cost, so use large M (small K)
            ident[key] = {"random": identity_check(d["random"][0], [10 ** 5]),
                          "power": identity_check(d["power"], [10 ** 5])}
    report.update({"overcount": oc1, "balance": bal, "gaps": gp, "identity": ident})
    fn = "ref_main.json" if which == "main" else "ref_heldout.json"
    json.dump(report, open(fn, "w"), indent=1)
    print("wrote", fn)

if __name__ == "__main__":
    main()
