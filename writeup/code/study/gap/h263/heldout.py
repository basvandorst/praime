# h263 held-out H1: prescribed-count formulas at l = 18 and l = 20, five random k each.
# Plus one UNREGISTERED extra: the yes-instance density of L_pi = {(x,k): pi(x) >= k}.
from sympy import isprime
import json, random

def satcount_comparison(l, k):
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
    return cnt

random.seed(1840)
fails, rows = [], []
for l in (18, 20):
    ks = [random.randrange(0, 2**l) for _ in range(5)]
    for k in ks:
        c = satcount_comparison(l, k)
        rows.append((l, k, c))
        if c != k:
            fails.append((l, k, c))
print("H1 trials:", len(rows), "failures:", len(fails), fails)
for r in rows: print("  l=%d k=%d count=%d ok=%s" % (r[0], r[1], r[2], r[1] == r[2]))

# unregistered extra: is L_pi sparse?  count yes-instances with |x|,|k| <= n bits.
extra = []
for n in range(2, 15):
    tot = 0
    pi = 0
    for x in range(2, 2**n):
        if isprime(x): pi += 1
        tot += min(pi, 2**n - 1)          # number of k in [1, 2^n) with pi(x) >= k
    extra.append((n, tot, 2**n))
    print("  n=%2d yes-instances=%d   2^n=%d   ratio=%s" % (n, tot, 2**n, tot // 2**n))
json.dump({"h1": rows, "h1_fail": fails, "sparsity": extra}, open("heldout.json","w"), indent=1)
