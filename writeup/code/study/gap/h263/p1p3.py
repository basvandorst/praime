# h263 idea 40: P1 (pi in #P, path count) and P3 (prescribed-count formulas), exact integers.
from sympy import isprime, prime
import json, random

# ---- P1: the NDTM "guess y in [0, 2^n), accept iff 2 <= y <= x and y prime".
# Accepting-path count = pi(x), counted by brute force over all 2^n paths.
p1_fail = []
for n in range(2, 13):
    # one x per length plus the extremes
    xs = [2**n - 1, 2**(n-1), 2**(n-1) + 1, (3 * 2**(n-1)) // 2]
    for x in xs:
        if x >= 2**n: continue
        paths = sum(1 for y in range(2**n) if 2 <= y <= x and isprime(y))
        pi_x = sum(1 for y in range(2, x+1) if isprime(y))
        if paths != pi_x:
            p1_fail.append((n, x, paths, pi_x))
print("P1 mismatches:", len(p1_fail), p1_fail[:5])

# ---- P3: formula on l variables with exactly k satisfying assignments.
# Construction: the comparison predicate C_k(y) = [ y < k ] on y in {0,1}^l (y = sum b_i 2^i).
# As a formula: OR over the 1-bits of k of ( prefix-equal above that bit AND bit is 0 ).
# Size O(l^2); here we only need that the SAT count is exactly k, checked by brute force.
def satcount_comparison(l, k):
    # clause set in DNF form: y < k  iff  exists j with k_j = 1, y_j = 0, y_i = k_i for all i > j
    terms = []
    for j in range(l):
        if (k >> j) & 1:
            t = {j: 0}
            for i in range(j+1, l):
                t[i] = (k >> i) & 1
            terms.append(t)
    cnt = 0
    for y in range(2**l):
        for t in terms:
            if all(((y >> i) & 1) == b for i, b in t.items()):
                cnt += 1
                break
    return cnt, len(terms)

p3_fail = []
random.seed(40)
trials = 0
for l in range(1, 17):
    ks = set([0, 1, 2**l, 2**l - 1, 2**(l-1)])
    ks |= set(random.randrange(0, 2**l + 1) for _ in range(6))
    for k in sorted(ks):
        if k > 2**l: continue
        if k == 2**l:
            cnt, nt = 2**l, 0   # k = 2^l: the constant-true formula
        else:
            cnt, nt = satcount_comparison(l, k)
        trials += 1
        if cnt != k:
            p3_fail.append((l, k, cnt))
print("P3 trials:", trials, "failures:", len(p3_fail), p3_fail[:5])

# ---- P4's consequence, checked on real data: pi(x_k) = k  <=>  p_k <= x_k < p_{k+1}
p4_fail = []
for k in range(1, 400):
    pk, pk1 = prime(k), prime(k+1)
    for x in (pk, pk1 - 1, (pk + pk1)//2):
        pix = sum(1 for y in range(2, x+1) if isprime(y))
        if (pix == k) != (pk <= x < pk1):
            p4_fail.append((k, x, pix))
    # and outside
    for x in (pk - 1, pk1):
        pix = sum(1 for y in range(2, x+1) if isprime(y))
        if (pix == k) != (pk <= x < pk1):
            p4_fail.append((k, x, pix))
print("P4 interval-identity failures:", len(p4_fail), p4_fail[:5])

json.dump({"p1_fail": p1_fail, "p3_trials": trials, "p3_fail": p3_fail,
           "p4_fail": p4_fail}, open("p1p3.json", "w"), indent=1)
