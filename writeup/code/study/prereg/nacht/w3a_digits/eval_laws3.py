import sys
from math import sqrt
from zfit import table, beta

SIGN5 = {0: 1, 1: -1, 3: 1, 4: -1, 5: 1, 7: -1}
SMALL5 = (2, 6)

def run(fn, lo, hi):
    T = table(fn)
    res = []
    z = []
    for n in range(lo, hi + 1):
        for w in (5, 7, 9):
            b, sb, m, sm = beta(n, w, T[(n, w)])
            z.append(((b + m) / sqrt(sb * sb + sm * sm), n, w, b, m))
    nbig = sum(1 for x in z if abs(x[0]) > 3)
    chi = sum(x[0] ** 2 for x in z) / len(z)
    res.append(("Z1 |beta + m| > 3 sigma in at most 1 cell", nbig <= 1, "%d of %d cells; worst %s" % (nbig, len(z), max(z, key=lambda x: abs(x[0]))[:3])))
    res.append(("Z1b mean ((beta + m)/sigma)^2 <= 2", chi <= 2, "%.3f" % chi))
    ok5 = []; ok7 = []; okb = []
    for n in range(lo, hi + 1):
        b5, _, m5, _ = beta(n, 5, T[(n, 5)])
        b7, _, m7, _ = beta(n, 7, T[(n, 7)])
        r = n % 8
        if r in SIGN5:
            ok5.append((n, m5 * SIGN5[r] >= 0.08, round(m5, 3)))
            ok7.append((n, m7 * SIGN5[r] > 0, round(m7, 4)))
            okb.append((n, b5 * SIGN5[r] < 0, round(b5, 3)))
        else:
            ok5.append((n, abs(m5) <= 0.1, round(m5, 3)))
    res.append(("Z2 m(n,5): sign by n mod 8, |m| >= 0.08 (|m| <= 0.1 at n = 2, 6 mod 8)", all(x[1] for x in ok5), str(ok5)))
    res.append(("Z2b beta(n,5) opposite sign", all(x[1] for x in okb), str(okb)))
    res.append(("Z3 m(n,7): same sign pattern", all(x[1] for x in ok7), str(ok7)))
    for name, ok, val in res:
        print("%-72s %s  %s" % (name, "PASS" if ok else "FAIL", val))

if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
