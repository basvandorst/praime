from zfit import table, beta
from math import sqrt
Q0 = 0.5 / 0.75 ** 2
def refined(fn, lo, hi, show=False):
    T = table(fn); acc = []
    for w in (5, 7, 9):
        for n in range(lo, hi + 1):
            r = T[(n, w)]
            b, sb, m, sm = beta(n, w, r)
            q = r["sqf"] / r["total"]
            bp = (q / Q0) * (1 - m) - 1
            z = (b - bp) / sqrt(sb * sb + sm * sm)
            acc.append(z)
            if show: print(n, w, "beta %+.4f  -m %+.4f  refined %+.4f  q %.4f  z_old %+.2f z_new %+.2f" % (b, -m, bp, q, (b + m) / sqrt(sb * sb + sm * sm), z))
    print(fn, "refined: mean z^2 %.3f, max |z| %.2f, n cells %d" % (sum(z * z for z in acc) / len(acc), max(abs(z) for z in acc), len(acc)))
refined("sparse_train.txt", 19, 33)
refined("sparse_test.txt", 34, 40, True)
