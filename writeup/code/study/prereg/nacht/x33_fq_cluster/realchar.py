"""L-polynomials of the quadratic characters chi_S(f) = prod_{a in S} legendre(f(a)) modulo prod_{a in S}(t - a),
all subsets S of F_q with |S| >= 2 (even AND odd on constants), q = 3, 5, 7.
L(u, chi) = sum_{f monic, deg f < |S|} chi(f) u^{deg f}; inverse zeros alpha_j (|alpha_j| = sqrt q, or 1 for the
trivial zero of an even character).  Normalised power sums p_n = sum_j (alpha_j / sqrt q)^n: the relative size of the
character's contribution to the irreducible count of degree n (zero at odd n for q = 3, S = F_3: L = 1 + 3u^2)."""
import itertools, numpy as np
from collections import Counter
def legendre(x, q):
    x %= q
    if x == 0: return 0
    return 1 if pow(x, (q - 1) // 2, q) == 1 else -1
for q in (3, 5, 7):
    print(f"q = {q}")
    table = Counter(); tot = {}
    for k in range(2, q + 1):
        for S in itertools.combinations(range(q), k):
            coef = [0] * k
            for d in range(k):
                for low in itertools.product(range(q), repeat=d):
                    f = list(low) + [1]
                    val = 1
                    for a in S:
                        v = 0
                        for c in reversed(f): v = (v * a + c) % q
                        val *= legendre(v, q)
                        if val == 0: break
                    coef[d] += val
            while len(coef) > 1 and coef[-1] == 0: coef.pop()
            table[(k, tuple(coef))] += 1
    for (k, coef), mult in sorted(table.items()):
        roots = np.roots(coef[::-1]) if len(coef) > 1 else np.array([])
        nontriv = [1 / r for r in roots if abs(abs(r) - 1) > 1e-9]   # inverse zeros alpha = 1/u, |alpha| = sqrt q
        ps = [sum((r / q ** 0.5) ** n for r in nontriv).real for n in range(4, 12)]
        tot.setdefault(k, []); tot[k].append((mult, ps))
        print(f"  |S|={k} x{mult:2d}: L = {list(coef)}; nontrivial |alpha|/sqrt q = {[round(abs(r)/q**0.5,3) for r in nontriv]}; p_n (n=4..11) = {[round(p,2) for p in ps]}")
    print('  sum over all characters of p_n^2 (n = 4..11):', [round(sum(m * p[i] ** 2 for lst in tot.values() for m, p in lst), 2) for i in range(8)])
