import sys
from zfit2 import table2, cell

SIGN = {0: 1, 1: -1, 3: 1, 4: -1, 5: 1, 7: -1}

def run(fn, lo, hi, lo9, hi9):
    T = table2(fn)
    res = []
    zs = []
    for n in range(lo, hi + 1):
        for w in (5, 7, 9):
            if w == 9 and not (lo9 <= n <= hi9): continue
            b, m, lam, pred, sig = cell(n, w, T[(n, w)])
            zs.append(((b - pred) / sig, n, w))
    nbig = sum(1 for z in zs if abs(z[0]) > 3)
    allow = max(1, round(0.01 * len(zs)))
    ms = sum(z[0] ** 2 for z in zs) / len(zs)
    res.append(("W1 refined link: |beta - pred| > 3 sigma in <= %d cells" % allow, nbig <= allow, "%d of %d; worst %s" % (nbig, len(zs), tuple(round(x, 2) for x in max(zs, key=lambda z: abs(z[0]))))))
    res.append(("W1b mean ((beta - pred)/sigma)^2 <= 1.5", ms <= 1.5, "%.3f" % ms))
    bad = []
    for n in range(lo, hi + 1):
        r = n % 8
        b5, m5, _, _, _ = cell(n, 5, T[(n, 5)])
        b7, m7, _, _, _ = cell(n, 7, T[(n, 7)])
        if r in SIGN:
            s = SIGN[r]
            if not (m5 * s >= 0.08): bad.append(("m5", n, round(m5, 3)))
            if not (b5 * s < 0): bad.append(("b5", n, round(b5, 3)))
            if not (m7 * s > 0): bad.append(("m7", n, round(m7, 4)))
            if not (b7 * s < 0): bad.append(("b7", n, round(b7, 4)))
        elif abs(m5) > 0.1:
            bad.append(("m5small", n, round(m5, 3)))
    res.append(("W2 period-8 signs (m5, b5, m7, b7; |m5| >= 0.08; |m5| <= 0.1 at 2, 6 mod 8)", not bad, "violations %s" % bad))
    for name, ok, val in res:
        print("%-80s %s  %s" % (name, "PASS" if ok else "FAIL", val))

if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
