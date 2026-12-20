import sys
from math import comb, sqrt
from validate_counts import formula
def table(fn):
    T = {}
    for line in open(fn):
        q = line.split()
        n, w = int(q[0]), int(q[1])
        T[(n, w)] = dict(total=int(q[3]), irr=int(q[5]), sqf=int(q[7]), mu=int(q[9]))
    return T
def beta(n, w, r):
    N = formula(n)
    Tn = 2 ** (n - 2) - (2 ** (n // 2 - 2) if n % 2 == 0 else 0)
    cb = comb(n - 1, w - 2) - (comb(n // 2 - 1, w - 2) if n % 2 == 0 else 0)
    e = N * cb / Tn
    return r["irr"] / e - 1, sqrt(2 / e), r["mu"] / r["sqf"], sqrt(2 / r["sqf"])
if __name__ == "__main__":
    T = table(sys.argv[1])
    sx = sy = sxy = sxx = 0
    for w in (5, 7, 9):
        print("w =", w)
        for res in range(8):
            row = []
            for n in range(int(sys.argv[2]), int(sys.argv[3]) + 1):
                if n % 8 != res or (n, w) not in T: continue
                b, sb, m, sm = beta(n, w, T[(n, w)])
                row.append("n%d b%+.3f(%.3f) m%+.3f(%.3f)" % (n, b, sb, m, sm))
            print("  n%%8=%d " % res + "  ".join(row))
