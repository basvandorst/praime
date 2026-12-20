import sys
from collections import defaultdict
sys.argv = ["x", "none"]
exec(open("check.py").read().rsplit("main()", 1)[0])
Wm = EXP[(Q - 1) // 3]
F4 = [0, 1, Wm, M(Wm, Wm)]
def evc(co, a):
    r = 0
    for c in reversed(co): r = M(r, a) ^ F4[c]
    return r
cases = [([3, 2, 1, 0, 1], [1], [2]), ([2, 1, 0, 0, 3, 0, 1], [0, 2], [1]), ([2, 2, 0, 0, 3, 0, 1], [3, 3], [1])]
for co, N, D in cases:
    fib = defaultdict(list)
    for x in range(Q): fib[evc(co, x)].append(x)
    n = bad = 0
    for a, rs in fib.items():
        if len(rs) != len(co) - 1: continue
        n += 1
        pred = M(evc(N, a), I(evc(D, a)))
        bad += beta_direct(rs) != pred
    print(co, "split fibres", n, "mismatches", bad)
