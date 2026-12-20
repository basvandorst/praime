import random, sys
sys.argv = ["x", "none"]
from collections import defaultdict
src = open("check.py").read().rsplit("main()", 1)[0]
exec(src)
W = EXP[(Q - 1) // 3]
F4 = [0, 1, W, M(W, W)]
def evc(coeffs, a):
    r = 0
    for c in reversed(coeffs): r = M(r, a) ^ c
    return r
random.seed(4)
tot = bad = 0; nL = 0
for d in (6, 8, 10):
    for _ in range(6):
        co = [random.choice(F4) for _ in range(d + 1)]
        co[d] = random.choice(F4[1:]); co[1] = random.choice(F4[1:])
        for i in range(3, d, 2): co[i] = 0
        fib = defaultdict(list)
        for x in range(Q): fib[evc(co, x)].append(x)
        pts = [(a, beta_direct(rs)) for a, rs in fib.items() if len(rs) == d]
        fit = None
        for b0 in F4:
            for b1 in F4:
                if all(B == b0 ^ M(b1, a) for a, B in pts): fit = (b0, b1)
        nL += 1; tot += len(pts); bad += fit is None
        print("d=%d split fibres=%d affine fit with b0,b1 in F4: %s" % (d, len(pts), fit is not None))
print("L tested", nL, "fibres", tot, "L without affine fit", bad)
