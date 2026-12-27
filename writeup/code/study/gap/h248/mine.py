"""Distance audit for idea 23: where do Li's factored integers sit relative to p?
Exact integers throughout.  H = floor(Y^(9/28)) by integer nth root."""
import json, sys
from sympy import nextprime, prevprime, integer_nthroot

def H_of(Y):            # floor(Y^(9/28)) exactly
    r, _ = integer_nthroot(Y**9, 28)
    return r

def audit(Y, n_primes=5):
    H = H_of(Y)
    out = {"Y": Y, "H": H, "primes": []}
    p = prevprime(Y)
    for _ in range(n_primes):
        q = nextprime(p)
        G = q - p                      # true gap; candidates are p+1 .. p+G
        cands = list(range(p + 1, p + G + 1))
        rec = {"p": p, "G": G, "H_over_G": H / G, "placements": {}}
        # bisection first query: midpoint of the window the locator must resolve
        for qname, y in (("y=p+1", p + 1), ("y=mid", p + max(1, G // 2))):
            for pname, lo, hi in (("i_below", y - H, y - 1), ("ii_above", y + 1, y + H)):
                dists = [abs(N - p) for N in (lo, hi)]
                # min |N-p| over the integer interval [lo,hi]
                mind = 0 if lo <= p <= hi else min(abs(lo - p), abs(hi - p))
                hit = sum(1 for c in cands if lo <= c <= hi)
                rec["placements"]["%s/%s" % (qname, pname)] = {
                    "interval": [lo, hi], "min_dist": mind, "max_dist": max(dists),
                    "p_factored": bool(lo <= p <= hi),
                    "cands_factored": hit, "cands_total": len(cands),
                    "frac": hit / len(cands)}
        out["primes"].append(rec)
        p = q
    return out

if __name__ == "__main__":
    res = [audit(int(float(a))) for a in sys.argv[1:]]
    json.dump(res, open("audit_%s.json" % ("heldout" if len(sys.argv) == 2 and
              sys.argv[1] == "1e14" else "main"), "w"), indent=1)
    for r in res:
        print("Y=%.0e  H=%d" % (r["Y"], r["H"]))
        for pr in r["primes"][:3]:
            print("  p=%d G=%d  H/G=%.1f" % (pr["p"], pr["G"], pr["H_over_G"]))
            for k, v in pr["placements"].items():
                print("    %-16s min|N-p|=%-6d max=%-7d p_factored=%-5s cands %d/%d (%.3f)"
                      % (k, v["min_dist"], v["max_dist"], v["p_factored"],
                         v["cands_factored"], v["cands_total"], v["frac"]))
