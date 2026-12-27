"""Union of Li-factored integers over a full parity bisection for the next prime after p."""
import json, sys
from sympy import nextprime, prevprime, isprime, integer_nthroot

def H_of(Y):
    r, _ = integer_nthroot(Y**9, 28); return r

def pi_gt(p, y):           # does (p, y] contain a prime?  (what the parity query decides)
    n = p + 1
    while n <= y:
        if isprime(n): return True
        n += 1
    return False

def bisect_queries(p, G):
    """Queries a binary search makes to locate the first prime in (p, p+G]."""
    lo, hi, qs = p + 1, p + G, []
    while lo < hi:
        mid = (lo + hi) // 2
        qs.append(mid)
        if pi_gt(p, mid): hi = mid
        else: lo = mid + 1
    return qs, lo

def run(Y, n_primes=5):
    H = H_of(Y); p = prevprime(Y); rows = []
    for _ in range(n_primes):
        q = nextprime(p); G = q - p
        qs, found = bisect_queries(p, G)
        assert found == q, (found, q)
        cands = set(range(p + 1, p + G + 1))
        for pname in ("i_below", "ii_above"):
            fac = set()
            for y in qs:
                fac |= set(range(y - H, y)) if pname == "i_below" else set(range(y + 1, y + H + 1))
            hit = len(cands & fac)
            mind = 0 if p in fac else min(abs(N - p) for N in fac)
            rows.append({"p": p, "G": G, "H": H, "queries": len(qs), "placement": pname,
                         "n_factored": len(fac), "min_dist": mind, "p_factored": p in fac,
                         "cands_factored": hit, "cands_total": len(cands),
                         "frac": hit / len(cands)})
        p = q
    return {"Y": Y, "H": H, "rows": rows}

if __name__ == "__main__":
    res = [run(int(float(a))) for a in sys.argv[1:]]
    tag = "heldout" if sys.argv[1:] == ["1e14"] else "main"
    json.dump(res, open("union_%s.json" % tag, "w"), indent=1)
    for r in res:
        print("Y=%.0e  H=%d" % (r["Y"], r["H"]))
        for w in r["rows"]:
            print("  p=%d G=%-3d q=%d %-9s  min|N-p|=%-3d p_fact=%-5s cands %2d/%-2d (%.3f)  |factored|=%d"
                  % (w["p"], w["G"], w["queries"], w["placement"], w["min_dist"],
                     w["p_factored"], w["cands_factored"], w["cands_total"], w["frac"], w["n_factored"]))
