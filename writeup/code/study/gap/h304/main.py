import sys, json, statistics
sys.path.insert(0, ".")
from vlib import *
from fractions import Fraction

def phi(a, b, c, d):
    den = (a+b)*(c+d)*(a+c)*(b+d)
    if den == 0: return None
    import math
    return (a*d - b*c)/math.sqrt(den)

def run(Y, npieces=400, nrecon=40, seedtag="grid"):
    X = isqrt(Y)
    xs = [X + 1 + (i*(X-1))//(npieces-1) for i in range(npieces)]
    xs = sorted(set(xs))
    tab = {(0,0):0, (0,1):0, (1,0):0, (1,1):0}
    inter_tot = 0; p3_fail = 0; p4_fail = 0; ratios = []; sm_hits = 0
    for i, x0 in enumerate(xs):
        l = ell_of(Y, x0); M = Mop(l); p = piece(Y, x0, M)
        inter_tot += p["inter"]
        if (p["Delta"] - p["absS"]) % 2 != 0: p3_fail += 1
        tab[(p["Delta"] % 2, p["F"] % 2)] += 1
        ratios.append(Fraction(p["absS"], l))
        # P5 side check: cheap predictor floor(2l/M) parity vs |S| parity
        if ((2*l)//M) % 2 == p["absS"] % 2: sm_hits += 1
        if i % max(1, len(xs)//nrecon) == 0:                 # P4 on a subsample
            r = reconstruct_F(Y, p); r2 = reconstruct_F(Y, p, p["Delta"]+2)
            if not (r == p["F"] and r2 - r == -1): p4_fail += 1
    a, b = tab[(0,0)], tab[(0,1)]; c, d = tab[(1,0)], tab[(1,1)]
    # first piece, reported separately (standing warning)
    l0 = ell_of(Y, X); M0 = Mop(l0); p0 = piece(Y, X, M0)
    med = statistics.median(ratios)
    return dict(Y=Y, n=len(xs), table=[a,b,c,d], phi=phi(a,b,c,d),
                inter_total=inter_tot, p3_fail=p3_fail, p4_fail=p4_fail,
                band_median_absS_over_l=float(med),
                first_piece=dict(x0=X, l=l0, M=M0, absS=p0["absS"],
                                 Delta=p0["Delta"], ratio=float(Fraction(p0["absS"], l0)),
                                 times_band_median=float(Fraction(p0["absS"], l0)/med)),
                p5_cheap_predictor_hit_rate=sm_hits/len(xs))

if __name__ == "__main__":
    out = [run(Y) for Y in (10**8, 10**10, 10**12)]
    json.dump(out, open("main.json", "w"), indent=1)
    for r in out:
        print("Y=%-14d n=%d table(DeltaxF)=%s phi=%+.4f inter=%d P3fail=%d P4fail=%d"
              % (r["Y"], r["n"], r["table"], r["phi"], r["inter_total"], r["p3_fail"], r["p4_fail"]))
        f = r["first_piece"]
        print("   band median |S|/l=%.5f   first piece |S|/l=%.5f (%.2fx band)  cheap-pred hit=%.3f"
              % (r["band_median_absS_over_l"], f["ratio"], f["times_band_median"],
                 r["p5_cheap_predictor_hit_rate"]))
