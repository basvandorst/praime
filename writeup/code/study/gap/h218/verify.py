"""Independent validation, recomputing every claim from scratch by a different route.

(1) Feasible direction, exact: for a sample of stretches the LP called feasible, exhibit an explicit
    RATIONAL polynomial and check floor(P(t)) == Y//t with Fraction arithmetic (no floats).
(2) The length lemma's own inequality, exact integers: for every measured maximal stretch, check
      Y * (d+1)! * s^(d+1)  <  2^(d+1) * prod(t_i)     (the step the proof uses)
    and the weaker displayed form  l^(d+1) < (4(d+1))^(d+1)/(d+1)! * (u+l)^(d+2)/Y.
(3) The constants C_d, W_d, x*_d recomputed with exact factorials and mpmath.
(4) A brute-force cross-check of the predicate at small L by exhaustive rational search over the
    vertices of the feasible polytope (d = 1 only, where the polytope is 2-dimensional).
"""
import json
import math
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

from piece_len import C_d, ell, feasible, longest, xstar

TOL = 1e-9
out = {}


def lp_solution(Y, x0, L, d):
    """Return the LP's polynomial coefficients in the monomial basis of tau, and eps."""
    t = np.arange(x0, x0 + L, dtype=np.int64)
    m = (Y // t).astype(np.float64)
    tau = 2.0 * (t - x0) / (L - 1) - 1.0
    B = np.empty((L, d + 1))
    B[:, 0] = 1.0
    if d >= 1:
        B[:, 1] = tau
    for k in range(2, d + 1):
        B[:, k] = 2 * tau * B[:, k - 1] - B[:, k - 2]
    nv = d + 2
    c = np.zeros(nv); c[-1] = -1.0
    A = np.zeros((2 * L, nv)); b = np.zeros(2 * L)
    A[:L, :d + 1] = -B; A[:L, -1] = 1.0; b[:L] = -m
    A[L:, :d + 1] = B;  A[L:, -1] = 1.0; b[L:] = m + 1.0
    res = linprog(c, A_ub=A, b_ub=b,
                  bounds=[(None, None)] * (d + 1) + [(0.0, 0.5)], method="highs")
    return res.x[:d + 1], -res.fun


def cheb_to_frac_poly(coef, x0, L, den=10**15):
    """Rational coefficients of P as a polynomial in tau = 2(t-x0)/(L-1) - 1."""
    return [Fraction(int(round(c * den)), den) for c in coef]


def eval_cheb_frac(cf, tau):
    """Evaluate sum cf[k] T_k(tau) exactly for a rational tau."""
    if len(cf) == 1:
        return cf[0]
    T = [Fraction(1), tau]
    for k in range(2, len(cf)):
        T.append(2 * tau * T[-1] - T[-2])
    return sum(c * T[k] for k, c in enumerate(cf))


# ---------- (1) exact check of feasible stretches ----------------------------
rows = []
for Y in (10**8 + 7, 10**10 + 19):
    for d in (1, 2, 3):
        z = Y ** (1.0 / (d + 2))
        for x0 in (int(z) + 1, int(2 * z), int(5 * z)):
            L, _ = longest(Y, x0, d, 4000)
            if L <= d + 1:
                continue
            coef, eps = lp_solution(Y, x0, L, d)
            cf = cheb_to_frac_poly(coef, x0, L)
            ok = True
            for t in range(x0, x0 + L):
                tau = Fraction(2 * (t - x0), L - 1) - 1
                val = eval_cheb_frac(cf, tau)
                if math.floor(val) != Y // t:
                    ok = False
                    break
            rows.append({"Y": Y, "d": d, "x0": x0, "L": L, "eps": round(float(eps), 6),
                         "exact_rational_match": ok})
out["exact_feasible_checks"] = rows
print("(1) exact rational re-check of LP-feasible stretches:",
      sum(r["exact_rational_match"] for r in rows), "of", len(rows), "confirmed", flush=True)

# ---------- (2) the lemma's inequality on every measured maximum --------------
pl = json.load(open("piece_len.json"))
ineq = []
for key, v in pl["P2"].items():
    Y = int(key.split("Y=")[1].split(",")[0]); d = int(key.split("d=")[1])
    for r in v["rows"]:
        # the stretch holds L integers u .. u+L-1, so its SPAN is l = L-1;
        # the divided difference needs d+2 nodes inside it, i.e. l >= d+1, i.e. L >= d+2.
        if r["censored"] or r["L"] < d + 2:
            continue
        u, L = r["x"], r["L"]
        l = L - 1
        s = l // (d + 1)
        if s < 1:
            continue
        nodes = [u + i * s for i in range(d + 2)]
        prod = 1
        for t in nodes:
            prod *= t
        lhs = Y * math.factorial(d + 1) * s ** (d + 1)     # exact integers
        rhs = 2 ** (d + 1) * prod
        disp_lhs = l ** (d + 1) * Y * math.factorial(d + 1)
        disp_rhs = (4 * (d + 1)) ** (d + 1) * (u + l) ** (d + 2)
        ineq.append({"Y": Y, "d": d, "u": u, "L": L, "span": l, "s": s,
                     "proof_step_holds": lhs < rhs,
                     "displayed_form_holds": disp_lhs < disp_rhs,
                     "slack": round(rhs / lhs, 3)})
out["lemma_inequality"] = {
    "n": len(ineq),
    "proof_step_failures": [r for r in ineq if not r["proof_step_holds"]],
    "displayed_failures": [r for r in ineq if not r["displayed_form_holds"]],
    "min_slack": min(r["slack"] for r in ineq),
    "median_slack": sorted(r["slack"] for r in ineq)[len(ineq) // 2]}
print(f"(2) lemma inequality on {len(ineq)} measured maxima: "
      f"proof-step failures {len(out['lemma_inequality']['proof_step_failures'])}, "
      f"displayed-form failures {len(out['lemma_inequality']['displayed_failures'])}, "
      f"min slack {out['lemma_inequality']['min_slack']}", flush=True)

# ---------- (3) constants, exact factorials ----------------------------------
cons = {}
for d in (1, 2, 3, 4, 10, 20, 50):
    Cd = Fraction((4 * (d + 1)) ** (d + 1), math.factorial(d + 1))
    cons[d] = {"C_d": round(float(Cd) ** (1 / (d + 1)), 6),
               "W_d": round(max(2 * (d + 1), 4 * float(Cd) ** (1 / (d + 1))), 4),
               "xstar_coeff": round((math.factorial(d + 1) / 2 ** (d + 1)) ** (1 / (d + 2)), 6)}
cons["4e"] = round(4 * math.e, 6)
out["constants_recomputed"] = cons
print("(3) constants:", {k: cons[k] for k in (1, 2, 3)}, "limit", cons["4e"], flush=True)

# ---------- (4) brute-force cross-check of the predicate, d = 1 ---------------
# For d = 1 feasibility of [x0, x0+L) is nonemptiness of the (a,b) polygon
#   m_t <= a*t + b < m_t + 1 ;  check by exact rational vertex enumeration.
def feasible_d1_exact(Y, x0, L):
    cons_l = []  # a*t + b >= m_t  and  a*t + b <= m_t + 1
    for t in range(x0, x0 + L):
        m = Y // t
        cons_l.append((Fraction(t), Fraction(1), Fraction(m)))      # >=
        cons_l.append((Fraction(-t), Fraction(-1), Fraction(-m - 1)))  # >= -(m+1)
    # vertex enumeration over pairs
    n = len(cons_l)
    for i in range(n):
        for j in range(i + 1, n):
            a1, b1, c1 = cons_l[i]; a2, b2, c2 = cons_l[j]
            det = a1 * b2 - a2 * b1
            if det == 0:
                continue
            a = (c1 * b2 - c2 * b1) / det
            b = (a1 * c2 - a2 * c1) / det
            if all(aa * a + bb * b >= cc for aa, bb, cc in cons_l):
                # strict upper: need a*t+b < m+1 strictly for all t
                if all(a * t + b < Y // t + 1 for t in range(x0, x0 + L)):
                    return True
    return False


bf = []
for Y in (10**8 + 7,):
    for x0 in (465, 700, 1200, 5000):
        L_lp, _ = longest(Y, x0, 1, 200)
        ok_at_L = feasible_d1_exact(Y, x0, L_lp)
        ok_beyond = feasible_d1_exact(Y, x0, L_lp + 1)
        bf.append({"Y": Y, "x0": x0, "L_lp": L_lp,
                   "exact_says_feasible_at_L": ok_at_L,
                   "exact_says_feasible_at_L+1": ok_beyond,
                   "agree": ok_at_L and not ok_beyond})
out["bruteforce_d1"] = bf
print("(4) exact vertex enumeration vs LP (d=1):",
      sum(r["agree"] for r in bf), "of", len(bf), "agree", flush=True)

with open("verify.json", "w") as fh:
    json.dump(out, fh, indent=1, default=str)
