"""Idea 50, P1-P4: the tapered shell, its flat density, the overcount, the fixed point.
Exact integers only.  No floats in any test; floats appear only in reported ratios."""
import json, math, random, sys
from sympy import divisors

def nd_flags(Y, A, M):
    """x in ND(Y,M) iff M*min(r,x-r) < x.  Returns list over x=1..A."""
    out = bytearray(A + 1)
    for x in range(1, A + 1):
        r = Y % x
        if M * min(r, x - r) < x: out[x] = 1
    return out

def nd_flags_bymult(Y, A, M):
    """Independent implementation: the two nearest multiples of x to Y.
    x in ND iff M*|N-Y| < x for N = q*x or (q+1)*x.  Uses multiplication, not r."""
    out = bytearray(A + 1)
    for x in range(1, A + 1):
        q = Y // x
        n1 = q * x; n2 = n1 + x
        if M * (Y - n1) < x or M * (n2 - Y) < x: out[x] = 1
    return out

def nd_flags_scan(Y, A, M, xs):
    """Third implementation on a sample: scan every N in the window and test x | N."""
    out = {}
    for x in xs:
        w = x // M + 1                      # |N-Y| < x/M  =>  |N-Y| <= ceil(x/M)-1 <= w
        hit = False
        for N in range(Y - w, Y + w + 1):
            if N % x == 0 and M * abs(N - Y) < x: hit = True; break
        out[x] = 1 if hit else 0
    return out

def rect_flags(Y, A, H):
    out = bytearray(A + 1)
    for x in range(1, A + 1):
        r = Y % x
        if min(r, x - r) < H: out[x] = 1
    return out

def spearman(v):
    n = len(v); rk = sorted(range(n), key=lambda i: v[i])
    rank = [0]*n
    for p, i in enumerate(rk): rank[i] = p
    mx = (n-1)/2; num = sum((i-mx)*(rank[i]-mx) for i in range(n))
    den = sum((i-mx)**2 for i in range(n))
    return num/den if den else 0.0

def run(Ys, Ms, label, seed=11):
    res = {"label": label, "P1": {}, "P2": [], "P3": [], "P4": []}
    trip = 0; fail12 = 0; fail13 = 0
    rnd = random.Random(seed)
    for Y in Ys:
        A = math.isqrt(Y)
        for M in Ms:
            f1 = nd_flags(Y, A, M); f2 = nd_flags_bymult(Y, A, M)
            d = sum(1 for x in range(1, A+1) if f1[x] != f2[x])
            fail12 += d; trip += A
            xs = sorted(rnd.sample(range(1, A+1), min(60, A)))
            f3 = nd_flags_scan(Y, A, M, xs)
            fail13 += sum(1 for x in xs if f1[x] != f3[x])
            # P2: flat density 2/M over [max(M,Y^(1/3)), A], 8 bins
            lo = max(M, round(Y ** (1/3))); nb = 8
            if A - lo > 8 * nb:
                edges = [lo + (A - lo) * i // nb for i in range(nb + 1)]
                cnts = []
                for i in range(nb):
                    c = sum(f1[edges[i]+1:edges[i+1]+1])
                    cnts.append(c / ((edges[i+1]-edges[i]) * 2 / M))
                H = A // M
                rc = []
                if H >= 1:
                    fr = rect_flags(Y, A, H)
                    for i in range(nb):
                        c = sum(fr[edges[i]+1:edges[i+1]+1])
                        rc.append(c / ((edges[i+1]-edges[i]) * 2 / M))
                res["P2"].append({"Y": Y, "M": M, "nd_bins": [round(v,4) for v in cnts],
                                  "nd_rho": round(spearman(cnts), 4),
                                  "rect_bins": [round(v,4) for v in rc],
                                  "rect_rho": round(spearman(rc), 4) if rc else None})
            # P3: overcount
            H = A // M
            if H >= 1:
                fr = rect_flags(Y, A, H)
                nnd = sum(f1[1:]); nre = sum(fr[1:])
                res["P3"].append({"Y": Y, "M": M, "nd": nnd, "rect": nre,
                                  "ratio": round(nre/nnd, 4),
                                  "pred": round(1 + math.log(M/2), 4),
                                  "rel": round((nre/nnd)/(1 + math.log(M/2)), 4)})
        # P4: ND(Y,A) == divisors of Y below A  (ND1 fixed point, H = 1)
        fa = nd_flags(Y, A, A)
        got = [x for x in range(1, A+1) if fa[x]]
        want = [d for d in divisors(Y) if d <= A]
        res["P4"].append({"Y": Y, "ok": got == want, "n": len(want)})
    res["P1"] = {"triples": trip, "fail_formula_vs_multiples": fail12,
                 "fail_formula_vs_Nscan": fail13}
    return res

if __name__ == "__main__":
    rnd = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
    out = {}
    for lab, Y0 in (("1e8", 10**8), ("1e10", 10**10)):
        Ys = [Y0] + [rnd.randrange(Y0, 2*Y0) for _ in range(5)]
        out[lab] = run(Ys, [32, 100, 316, 1000], lab)
    json.dump(out, open("shell.json", "w"), indent=1)
    for lab, r in out.items():
        print(lab, "P1", r["P1"])
        print("   P4 all ok:", all(d["ok"] for d in r["P4"]),
              "divisor counts", [d["n"] for d in r["P4"]])
        for d in r["P3"][:8]: print("   P3", d["M"], d["ratio"], d["pred"], d["rel"])
        for d in r["P2"][:4]: print("   P2 M=%d nd_rho=%.3f rect_rho=%s" % (d["M"], d["nd_rho"], d["rect_rho"]), d["nd_bins"])
