"""Referee of Lemma CF (h145): the minimiser k0 of k^2 gamma + ||k beta|| (k >= 1) is a
record low of ||k beta||, hence a convergent denominator.  Exact rationals.
Also checks: k0 <= (3/2)^(1/3) gamma^(-1/3) (Lemma D) and k0 is a convergent denominator
of beta (computed by the Euclidean algorithm on the rational beta)."""
import json, random, sys
from fractions import Fraction as Fr

def convergent_denominators(beta, qmax):
    # beta = a/b exact rational in [0,1); return convergent denominators <= qmax
    a, b = beta.numerator, beta.denominator
    h0, h1 = 1, 0; k0, k1 = 0, 1  # standard recurrences
    qs = []
    while b:
        q, r = divmod(a, b)
        h0, h1 = q*h0 + h1, h0
        k0, k1 = q*k0 + k1, k0
        qs.append(k0)
        a, b = b, r
    return [q for q in qs if 1 <= q <= qmax]

def dist(x):
    f = x - (x.numerator // x.denominator)
    return min(f, 1 - f)

def run(gamma, n, seed):
    random.seed(seed)
    g = Fr(gamma)
    K = int((1.5 ** (1/3)) * gamma ** (-1/3)) + 2   # Lemma D bound (+2 safety)
    Kb = 4 * K                                       # brute-force range
    bad_record = bad_conv = bad_D = 0
    tie = 0
    for _ in range(n):
        beta = Fr(random.getrandbits(53), 1 << 53)
        vals = [k*k*g + dist(k*beta) for k in range(1, Kb + 1)]
        m = min(vals)
        k0 = vals.index(m) + 1
        if vals.count(m) > 1: tie += 1
        # record low: ||k beta|| > ||k0 beta|| for all k < k0
        d0 = dist(k0*beta)
        if any(dist(k*beta) <= d0 for k in range(1, k0)): bad_record += 1
        if k0 not in convergent_denominators(beta, Kb): bad_conv += 1
        if k0 ** 3 * g > Fr(3, 2): bad_D += 1
    return dict(gamma=gamma, n=n, K_D=K, brute_range=Kb, ties=tie,
                not_record_low=bad_record, not_convergent=bad_conv, violates_lemma_D=bad_D)

if __name__ == "__main__":
    out = [run(1e-4, 20000, 1), run(1e-6, 20000, 2)]
    for o in out: print(o)
    json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "ref_cf.json", "w"), indent=1)
