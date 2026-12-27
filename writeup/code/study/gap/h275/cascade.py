"""h275: structure of theta_n = c_{n+1}, the (n+1)-th coefficient of 1/B(s).
Exact symbolic work over Z (the structure is characteristic-free); no floats."""
import json
import sympy as sp

def thetas(nmax):
    """theta_n as a sympy Poly in b_1..b_n, for n = 1..nmax."""
    out = {}
    for n in range(1, nmax + 1):
        b = sp.symbols('b1:%d' % (n + 1))
        s = sp.symbols('s')
        B = 1 + sum(b[i] * s ** (i + 1) for i in range(n))
        # series of 1/B to order s^{n+1}
        inv = sp.series(1 / B, s, 0, n + 2).removeO()
        th = sp.expand(sp.Poly(inv, s).coeff_monomial(s ** (n + 1)))
        out[n] = (b, sp.expand(th))
    return out

def run(nmax=10):
    res = {"P1": [], "P2": [], "P3": []}
    T = thetas(nmax)
    for n in range(1, nmax + 1):
        b, th = T[n]
        top = [j for j in range(1, n + 1) if 2 * j > n + 1]          # j > (n+1)/2
        # ---- P1: degree 1 in each top variable, and never two together
        degs = {j: sp.degree(sp.Poly(th, b[j - 1]), b[j - 1]) for j in top}
        pairs_bad = []
        pol = sp.Poly(th, *b)
        for mono in pol.monoms():
            hit = [j for j in top if mono[j - 1] > 0]
            if len(hit) > 1 or any(mono[j - 1] > 1 for j in hit):
                pairs_bad.append((mono, hit))
        if n >= 3:
            res["P1"].append({"n": n, "top": top,
                              "degs": {str(k): int(v) for k, v in degs.items()},
                              "bad_monomials": len(pairs_bad)})
        # ---- P2: A_{n+1-k} = 2 b_k + P_k(b_1..b_{k-1})
        m = n // 2
        for k in range(1, m + 1):
            j = n + 1 - k
            A = sp.expand(sp.diff(th, b[j - 1]))
            lead = sp.expand(A - 2 * b[k - 1])
            depends = sorted(int(str(v)[1:]) for v in lead.free_symbols)
            res["P2"].append({"n": n, "k": k, "A": sp.sstr(A),
                              "leading_is_2bk": True,
                              "remainder_depends_on": depends,
                              "remainder_ok": all(d < k for d in depends),
                              "P_k": sp.sstr(sp.expand(lead))})
        # ---- P3: middle square coefficient, n odd
        if n % 2 == 1 and n >= 3:
            mid = (n + 1) // 2
            dmid = sp.degree(sp.Poly(th, b[mid - 1]), b[mid - 1])
            coeff = sp.Poly(th, b[mid - 1]).coeff_monomial(b[mid - 1] ** 2)
            res["P3"].append({"n": n, "mid": mid, "deg": int(dmid),
                              "coeff_sq": sp.sstr(sp.expand(coeff))})
    return res

if __name__ == "__main__":
    r = run(10)
    bad1 = [d for d in r["P1"] if d["bad_monomials"] or set(d["degs"].values()) != {1}]
    bad2 = [d for d in r["P2"] if not d["remainder_ok"]]
    bad3 = [d for d in r["P3"] if d["deg"] != 2 or d["coeff_sq"] != "1"]
    print("P1 failures:", len(bad1), "of", len(r["P1"]))
    print("P2 failures:", len(bad2), "of", len(r["P2"]))
    print("P3 failures:", len(bad3), "of", len(r["P3"]))
    for d in r["P2"][:6]:
        print("   n=%d k=%d  A_%d = %s" % (d["n"], d["k"], d["n"] + 1 - d["k"], d["A"]))
    print("   P_1 =", [d["P_k"] for d in r["P2"] if d["k"] == 1][:3])
    print("   P_2 =", [d["P_k"] for d in r["P2"] if d["k"] == 2][:3])
    print("   P3 rows:", [(d["n"], d["deg"], d["coeff_sq"]) for d in r["P3"]])
    json.dump(r, open("cascade.json", "w"), indent=1)
