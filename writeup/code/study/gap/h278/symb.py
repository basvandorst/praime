"""Referee of section 319, symbolic half: Lemmas 1-4 over Z[b], exact.
Own implementation: series inversion by recursion, monomial support by sympy expansion."""
import json, sys
from sympy import symbols, expand, Poly, diff, simplify, factor_list

def theta_sym(n):
    b = symbols('b1:%d' % (n + 1))
    c = [0] * (n + 2); c[0] = 1
    for k in range(1, n + 2):
        c[k] = expand(-sum(b[i - 1] * c[k - i] for i in range(1, min(k, n) + 1)))
    return expand(c[n + 1]), b

def T_set(n):
    return [j for j in range(1, n + 1) if 2 * j > n + 1]

out = {"lemma2": [], "lemma3": [], "lemma4": [], "Tset": {}}
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10

for n in range(1, NMAX + 1):
    th, b = theta_sym(n)
    m = n // 2
    T = T_set(n)
    # O2: T == {n+1-k : 1<=k<=m} ?
    pred = sorted(n + 1 - k for k in range(1, m + 1))
    out["Tset"][n] = {"T": T, "pred": pred, "equal": T == pred,
                      "mid_in_T": (n % 2 == 1) and ((m + 1) in T)}
    P = Poly(th, *b) if n > 0 else None
    # O2/O3: no monomial with two factors from T (squares included)
    bad2 = []
    for mono in P.monoms():
        deg_in_T = sum(mono[j - 1] for j in T)
        if deg_in_T > 1:
            bad2.append(mono)
    out["lemma2"].append({"n": n, "violations": len(bad2), "examples": bad2[:3]})
    # O1: A_{n+1-k} = 2 b_k + P_k, P_k free of b_i for i>=k
    for k in range(1, m + 1):
        j = n + 1 - k
        A = expand(diff(th, b[j - 1]))
        # A must not involve any b_i with i in T
        involvesT = [i for i in T if A.has(b[i - 1])]
        Pk = expand(A - 2 * b[k - 1])
        bad_support = [i for i in range(k, n + 1) if Pk.has(b[i - 1])]
        out["lemma3"].append({"n": n, "k": k, "A_involves_T": involvesT,
                              "Pk_bad_support": bad_support, "Pk": str(Pk)})
    # O3/Lemma 4: middle variable
    if n % 2 == 1:
        mid = b[m]  # b_{m+1}
        pm = Poly(th, mid)
        coeffs = pm.all_coeffs()
        out["lemma4"].append({"n": n, "deg": pm.degree(),
                              "sq_coeff": str(coeffs[-3]) if pm.degree() == 2 else None})

print(json.dumps({"Tset_all_equal": all(v["equal"] for v in out["Tset"].values()),
                  "mid_never_in_T": not any(v["mid_in_T"] for v in out["Tset"].values()),
                  "lemma2_violations": sum(d["violations"] for d in out["lemma2"]),
                  "lemma3_A_involves_T": sum(len(d["A_involves_T"]) for d in out["lemma3"]),
                  "lemma3_Pk_bad_support": sum(len(d["Pk_bad_support"]) for d in out["lemma3"]),
                  "lemma3_checks": len(out["lemma3"]),
                  "lemma4": out["lemma4"]}, indent=1))
json.dump(out, open("symb.json", "w"), indent=1)
