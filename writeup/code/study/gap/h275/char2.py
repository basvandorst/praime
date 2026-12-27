"""h275: P6 (characteristic 2 must fail twice over) and P8 (explicit Gauss-sum form)."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from field import Fq
from walsh import all_tuples, theta_vals, walsh_brute, canon

def modsq_spectrum(q, n):
    F = Fq(q); B = all_tuples(F, n); FV = theta_vals(F, B)
    vals, nonrat = {}, 0
    for r in range(B.shape[0]):
        _, m2, rat = walsh_brute(F, n, B, FV, B[r])
        if not rat: nonrat += 1
        else: vals[m2] = vals.get(m2, 0) + 1
    return {"q": q, "n": n, "q^n": q ** n, "distinct_modsq": len(vals),
            "spectrum": {str(k): v for k, v in sorted(vals.items())}, "nonrational": nonrat}

def gauss_form(q, n):
    """n odd: check W(y) = q^m * psi(d) * g with g = sum_u psi(u^2), exactly."""
    F = Fq(q); p, m = F.p, n // 2
    B = all_tuples(F, n); FV = theta_vals(F, B)
    gc = np.bincount(F.TR[F.MUL[np.arange(q), np.arange(q)]], minlength=p)
    bad = 0
    for r in range(B.shape[0]):
        wb, _, _ = walsh_brute(F, n, B, FV, B[r])
        ok = False
        for d in range(p):                       # psi(d) shifts the exponent by d
            shifted = np.array([gc[(t - d) % p] for t in range(p)], dtype=object) * (q ** m)
            if canon(shifted, p) == wb:
                ok = True; break
        if not ok: bad += 1
    return {"q": q, "n": n, "gauss_form_failures": bad, "n_y": int(B.shape[0]),
            "g_counts": [int(x) for x in gc]}

if __name__ == "__main__":
    out = {"P6": [], "P8": []}
    for q, n in [(2, 2), (2, 3), (2, 4), (4, 2), (4, 3)]:
        r = modsq_spectrum(q, n); out["P6"].append(r)
        print("char2  q=%d n=%d  distinct |W|^2 = %d   spectrum %s  (q^n = %d)"
              % (q, n, r["distinct_modsq"], r["spectrum"], r["q^n"]))
    for q, n in [(3, 3), (3, 5), (5, 3), (7, 3), (9, 3)]:
        r = gauss_form(q, n); out["P8"].append(r)
        print("gauss  q=%-2d n=%d  failures=%d of %d   g counts %s"
              % (q, n, r["gauss_form_failures"], r["n_y"], r["g_counts"]))
    json.dump(out, open("char2_gauss.json", "w"), indent=1)
