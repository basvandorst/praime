"""h289: where the wrap-class formula is exact, and the band total cross-checked by brute force.

The formula nwrap = ((l-1)^2+c)//x0 - c//x0 + 1 counts the RANGE of w(t)=floor((t^2+c)/x0).
It equals the number of distinct values only when w skips nothing, i.e. when the step
(2t+1)/x0 < 1 for every t < l, i.e. l <= (x0+1)/2.  Checked both inside and outside that regime,
and the band is checked for which regime it is in.
"""
import json, math, random

rng = random.Random(20261227289)
res = {}


def nwrap_formula(x0, l, c):
    return (((l - 1) ** 2 + c) // x0) - (c // x0) + 1


def nwrap_brute(x0, l, c):
    return len({(t * t + c) // x0 for t in range(l)})


# ---- regime test ---------------------------------------------------------------------
inside = {"n": 0, "fail": 0}
outside = {"n": 0, "fail": 0}
for _ in range(3000):
    x0 = rng.randrange(50, 4000)
    l = rng.randrange(5, 400)
    c = rng.randrange(0, 10 * x0)
    d = inside if l <= (x0 + 1) // 2 else outside
    d["n"] += 1
    if nwrap_brute(x0, l, c) != nwrap_formula(x0, l, c):
        d["fail"] += 1
res["regime"] = {"l_le_half_x0": inside, "l_gt_half_x0": outside}

# ---- is the band inside the regime? ---------------------------------------------------
band_regime = []
for Y in (10**8, 10**10, 10**12, 10**14, 10**16):
    A = math.isqrt(Y)
    x = max(4, int(A * 0.55))
    ok = tot = 0
    worst = 0.0
    while x < A:
        l = max(2, int(round((x ** 4 / Y) ** (1 / 3))))
        if x + l > A:
            l = A - x
        if l < 2:
            break
        tot += 1
        ok += (l <= (x + 1) // 2)
        worst = max(worst, l / x)
        x += l
    band_regime.append({"Y": Y, "pieces": tot, "frac_in_regime": round(ok / tot, 3),
                        "max_l_over_x0": round(worst, 5)})
res["band_in_regime"] = band_regime

# ---- band total, brute-forced at the two scales where that is affordable --------------
def band_total(Y, mode):
    A = math.isqrt(Y)
    x = max(4, int(A * 0.55))
    tot = 0
    while x < A:
        l = max(2, int(round((x ** 4 / Y) ** (1 / 3))))
        if x + l > A:
            l = A - x
        if l < 2:
            break
        c = Y - x * x
        tot += (nwrap_formula(x, l, c) if mode == "f" else nwrap_brute(x, l, c))
        x += l
    return tot

cross = []
for Y in (10**8, 10**10, 10**12):
    cross.append({"Y": Y, "formula": band_total(Y, "f"), "brute": band_total(Y, "b")})
res["band_total_crosscheck"] = cross

# ---- the derived law: per piece l^2/x0, pieces x/l, block cost ~ l, total Y^(1/3) -----
pred = []
for Y in (10**8, 10**10, 10**12, 10**14, 10**16):
    pred.append({"Y": Y, "Y^(1/3)": round(Y ** (1 / 3), 1),
                 "measured_total": band_total(Y, "f") if Y <= 10**12 else None})
res["against_Y_third"] = pred

print(json.dumps(res, indent=1))
json.dump(res, open("wrap2.json", "w"), indent=1)
