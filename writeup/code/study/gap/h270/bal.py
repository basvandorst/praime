"""Idea 50, P5-P6: the ND3 balance read as a WINDOW length, and the cost of branch 2.
x in ND(Y,M) iff M*min(r,x-r) < x  <=>  M < x/t for t = min(r,x-r) > 0 (t = 0: always).
So |ND(Y,M)| = #{t=0} + #{t>0 : x/t > M}: one exact pass, then a full integer M grid."""
import json, math, random, sys

def curve(Y):
    A = math.isqrt(Y)
    zero = 0; ratios = []
    for x in range(1, A + 1):
        r = Y % x; t = r if r < x - r else x - r
        if t == 0: zero += 1
        else: ratios.append((x, t))
    # exact comparison: x/t > M  <=>  x > M*t
    ratios.sort(key=lambda p: p[0] / p[1])
    keys = [p[0] / p[1] for p in ratios]
    import bisect
    best = None
    Mmax = int(4 * math.sqrt(2) * Y ** 0.25) + 10
    for M in range(1, Mmax + 1):
        # count exactly, no float: #{(x,t) : x > M*t}
        i = bisect.bisect_right(keys, M)          # candidates above: keys > M
        # verify boundary exactly on a small neighbourhood
        c = len(keys) - i
        j = i
        while j > 0 and keys[j-1] >= M - 1e-9:
            x, t = ratios[j-1]
            if x > M * t: c += 1
            j -= 1
        cost = M + zero + c
        if best is None or cost < best[1]: best = (M, cost, zero + c)
    return A, best

def run(Y0, per, seed, lab):
    rnd = random.Random(seed); rows = []
    for _ in range(per):
        Y = rnd.randrange(Y0, 2 * Y0)
        A, (M, cost, nd) = curve(Y)
        Hstar = A / M
        rows.append({"Y": Y, "Mstar": M, "cost": cost, "nd_at_Mstar": nd,
                     "cost_over_ref": round(cost / (2 * math.sqrt(2) * Y ** 0.25), 4),
                     "Hstar": round(Hstar, 2),
                     "Hstar_over_pred": round(Hstar / (Y ** 0.25 / math.sqrt(2)), 4),
                     "Mstar_over_pred": round(M / (math.sqrt(2) * Y ** 0.25), 4)})
    med = lambda k: sorted(r[k] for r in rows)[len(rows)//2]
    return {"label": lab, "rows": rows,
            "median_Hstar_over_pred": med("Hstar_over_pred"),
            "median_Mstar_over_pred": med("Mstar_over_pred"),
            "median_cost_over_ref": med("cost_over_ref")}

if __name__ == "__main__":
    out = {}
    for lab, Y0, per in (("1e8", 10**8, 24), ("1e10", 10**10, 24)):
        out[lab] = run(Y0, per, 2026, lab)
        r = out[lab]
        print(lab, "median H*/pred", r["median_Hstar_over_pred"],
              " median M*/pred", r["median_Mstar_over_pred"],
              " median cost/2sqrt2Y^(1/4)", r["median_cost_over_ref"])
    # P6: branch 2 cost for h = ln^2 Y against the Y^(1/3) baseline
    p6 = []
    for k in (8, 10, 12, 13, 16, 20):
        Y = 10.0 ** k; h = math.log(Y) ** 2
        p6.append({"log10Y": k, "h": round(h, 2),
                   "sqrtY_over_h": math.sqrt(Y) / h,
                   "Y13": Y ** (1/3),
                   "ratio": round((math.sqrt(Y) / h) / Y ** (1/3), 4)})
        print("   P6 10^%d: sqrtY/h = %.4g, Y^(1/3) = %.4g, ratio %.4f"
              % (k, math.sqrt(Y)/h, Y**(1/3), (math.sqrt(Y)/h)/Y**(1/3)))
    out["P6"] = p6
    json.dump(out, open("bal.json", "w"), indent=1)
