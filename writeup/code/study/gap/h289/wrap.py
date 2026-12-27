"""h289 repair of P8 + the coordinator's inactivity question, priced over the whole band.

(1) P8 as registered used dual = Y(l-1)^2/x0^3, i.e. the LEADING coefficient only.  The ladder
    piece is P2(t) = Y/x0 - Y t/x0^2 + Y t^2/x0^3, whose largest value is the CONSTANT term
    Y/x0.  Section 287's dual length is the max of the whole polynomial, so the registered
    formula was wrong, not the transpose.  Recomputed here both ways.

(2) Section 335's forced segment is the wrap class w = 0 of w(t) = floor((t^2+c)/x0).  Every
    wrap class is an interval (w is monotone in t), so the closed form extends to all of them.
    Price: wrap classes per piece, then summed over the whole band, as an exponent in Y.
"""
import json, math, random

SEED = 20261227289
rng = random.Random(SEED)

res = {}

# ---- (1) P8 repaired: dual length with the full polynomial ---------------------------
rows = []
for Y in (10**8, 10**10, 10**12, 10**14):
    A = math.isqrt(Y)
    ge_lead = ge_full = n = 0
    for _ in range(60):
        x0 = rng.randrange(max(4, int(A * 0.55)), A)
        l = max(2, round((x0 ** 4 / Y) ** (1 / 3)))
        dual_lead = (Y * (l - 1) ** 2) // x0 ** 3
        dual_full = Y // x0                      # = P2(0), the max of the real piece polynomial
        n += 1
        ge_lead += (dual_lead >= l)
        ge_full += (dual_full >= l)
    rows.append({"Y": Y, "n": n,
                 "frac_dual_ge_l_leading_only": round(ge_lead / n, 3),
                 "frac_dual_ge_l_full_polynomial": round(ge_full / n, 3)})
res["P8_repaired"] = rows

# ---- (2) wrap classes: formula, verified, then priced over the band ------------------
def nwrap_formula(x0, l, c):
    return (((l - 1) ** 2 + c) // x0) - (c // x0) + 1

fails = 0
checks = 0
for _ in range(400):                       # verify the formula against the brute set
    x0 = rng.randrange(50, 4000)
    l = rng.randrange(5, 400)
    c = rng.randrange(0, 10 * x0)
    brute = len({(t * t + c) // x0 for t in range(l)})
    if brute != nwrap_formula(x0, l, c):
        fails += 1
    checks += 1
res["wrap_formula"] = {"checks": checks, "failures": fails}

# total wrap classes over the whole band, exactly, by the formula
def band_total(Y):
    A = math.isqrt(Y)
    tot = 0
    x = max(4, int(A * 0.55))
    npieces = 0
    while x < A:
        l = max(2, int(round((x ** 4 / Y) ** (1 / 3))))
        if x + l > A:
            l = A - x
        if l < 2:
            break
        c = Y - x * x
        tot += nwrap_formula(x, l, c)
        npieces += 1
        x += l
    return tot, npieces

tt = []
for Y in (10**8, 10**10, 10**12, 10**14, 10**16):
    tot, npc = band_total(Y)
    tt.append({"Y": Y, "wrap_total": tot, "pieces": npc,
               "exp_total": round(math.log(tot) / math.log(Y), 4),
               "exp_pieces": round(math.log(npc) / math.log(Y), 4)})
res["band_total"] = tt
# fitted exponent of the total between consecutive scales
fits = []
for i in range(len(tt) - 1):
    fits.append(round(math.log(tt[i + 1]["wrap_total"] / tt[i]["wrap_total"]) /
                      math.log(tt[i + 1]["Y"] / tt[i]["Y"]), 4))
res["fitted_exponent_consecutive"] = fits
res["one_third"] = round(1 / 3, 4)

print(json.dumps(res, indent=1))
json.dump(res, open("wrap.json", "w"), indent=1)
