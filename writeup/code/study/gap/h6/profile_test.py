# Test: is D_j(c) a function of the linear-complexity profile of c (as a sequence c_1..c_m, top coefficient first),
# or of the profile of the reversed sequence, or of the profile of c as the coefficient sequence of the class
# representative g = t^n + c_1 t^{n-1} + ... ? Also: which coordinates of c does D_j depend on?
import numpy as np, itertools, sys, collections, json
from core import *

def test(q, n, m, j):
    k = n - m; D = pair_counts(q, n, m, j)
    res = {}
    for name, fn in [("profile_top_first", lambda c: tuple(linear_complexity_profile(list(c), q))),
                     ("profile_reversed", lambda c: tuple(linear_complexity_profile(list(c)[::-1], q))),
                     ("final_L_top_first", lambda c: linear_complexity_profile(list(c), q)[-1]),
                     ("final_L_reversed", lambda c: linear_complexity_profile(list(c)[::-1], q)[-1])]:
        groups = collections.defaultdict(set)
        for code in range(q ** m):
            c = code_to_class(code, q, m)
            groups[fn(c)].add(int(D[code]))
        ambiguous = sum(1 for v in groups.values() if len(v) > 1)
        res[name] = (len(groups), ambiguous)
    # coordinate dependence: for each coordinate i, is D invariant under changing c_i?
    dep = []
    Dr = D.reshape([q] * m)
    for i in range(m):
        dep.append(bool(np.any(Dr != np.take(Dr, [0], axis=i))))
    vals = sorted(set(D.tolist()))
    print("q n m j", q, n, m, j, "k", k, "depth", min(j - k, m - j), "distinct", len(vals),
          "| profile groups (count, ambiguous):", res, "| depends on c_i (i=1..m):", dep)
    return vals

if __name__ == "__main__":
    out = {}
    cases = [(3, 7, 5, 3), (3, 7, 5, 4), (3, 8, 6, 4), (3, 8, 5, 4), (3, 9, 7, 4), (3, 9, 7, 5), (3, 9, 6, 4), (3, 9, 6, 5),
             (3, 10, 8, 5), (3, 10, 7, 5), (3, 10, 7, 4), (3, 10, 6, 5), (5, 7, 5, 3), (5, 7, 5, 4), (5, 8, 6, 4), (5, 8, 5, 4)]
    for args in cases:
        out[str(args)] = test(*args)
    json.dump(out, open("profile_values.json", "w"))
