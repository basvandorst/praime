# Second check, other route: D_j(c) = sum over f in the class of #{monic divisors of f of degree j}, by enumeration of
# the class and trial division. Recomputes the depth-1 values, the variance law and the parity identity for two cases.
import sys, itertools, math
from collections import defaultdict
from lib_h3 import monics, divmod_, deg, cls, factor, irreducibles
def run(q, n, m):
    k = n - m; core = [j for j in range(n + 1) if k < j < m]
    irr = irreducibles(q, n)
    byclass = defaultdict(list)
    for f in monics(q, n): byclass[cls(f, m)].append(f)
    divs = {j: list(monics(q, j)) for j in core}
    stats = {}
    for j in core:
        vals = []
        for c, fs in byclass.items():
            vals.append(sum(sum(1 for a in divs[j] if not divmod_(f, a, q)[1]) for f in fs))
        mean = sum(vals) / len(vals); var = sum((v - mean) ** 2 for v in vals) / len(vals)
        stats[j] = (sorted(set(vals)), mean / q ** k, var / (q ** k * (1 - 1 / q) * min(j - k, m - j)))
    # parity identity: #irreducibles in class ≡ (sum_f 2^omega(f))/2 mod 2  and  sum_f d(f) ≡ #squares mod 2
    bad = 0
    for c, fs in byclass.items():
        ex = [factor(f, q, irr) for f in fs]
        irrc = sum(1 for e in ex if len(e) == 1 and e[0] == 1)
        pp = sum(1 for e in ex if len(e) == 1)
        two = sum(2 ** len(e) for e in ex)
        dsum = sum(math.prod(v + 1 for v in e) for e in ex)
        sq = sum(1 for e in ex if all(v % 2 == 0 for v in e))
        if (two // 2) % 2 != pp % 2 or dsum % 2 != sq % 2: bad += 1
    return stats, bad, len(byclass)
for q, n, m in [(3, 6, 4), (3, 6, 5), (2, 8, 6), (5, 6, 4)]:
    st, bad, ncl = run(q, n, m)
    print("q=%d n=%d m=%d classes=%d parity-identity failures=%d" % (q, n, m, ncl, bad))
    for j, (vals, mr, vr) in st.items():
        print("   j=%d values=%s mean/h=%.3f var/(h(1-1/q)depth)=%.3f" % (j, vals, mr, vr))
