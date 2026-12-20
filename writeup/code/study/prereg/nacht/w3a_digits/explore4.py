from hist import *
H = load("hist_train.txt")
for key in ("w", "b11", "runs"):
    for kind in ("irr", "mu"):
        print(key, kind)
        for m in range(2, 13):
            row = []; tx = td = 0
            for n in range(12, 25):
                x, d = (chi2_irr if kind == "irr" else chi2_mu)(H, n, key, m)
                if d <= 0: row.append("  -  "); continue
                row.append("%5.2f" % (x / d)); tx += x; td += d
            print("  m=%2d" % m, " ".join(row), " pooled %.3f (dof %d)" % (tx / td if td else 0, td))
