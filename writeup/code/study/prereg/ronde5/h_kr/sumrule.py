from predict import WP, D
from consts import S0, M, irr
for n in (24, 25, 26, 27):
    rows = {int(l.split()[1]): (float(l.split()[2]), float(l.split()[3])) for l in open("krh_%d.txt" % n) if l.startswith("HLDEG ") and l.split()[1].isdigit()}
    print("n =", n, " k: (S0/M) sum_{deg d=k} w_d [sum_{d|h} E(h)]/base  vs  2 (S0/M) sum w_d/Phi(d)   and  (V_HL - V_diag) column")
    tot1 = tot2 = 0
    for k in range(0, n - 2):
        a, b = rows[k]
        p = float(2 * S0 / M * D(WP[k]))
        tot1 += a; tot2 += p
        if k <= 12 or k >= n - 8:
            print("  %2d  %+.6f  %+.6f  diff %+.6f   %+.6f" % (k, a, p, a - p, b))
    print("  total  %.6f  %.6f" % (tot1, tot2))
