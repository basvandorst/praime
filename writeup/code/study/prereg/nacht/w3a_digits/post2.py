from laws import *
P = load_pos("hist_train.txt"); P.update(load_pos("hist_test.txt")); P.update(load_pos("hist_32.txt"))
for par in (1, 0):
    bins = {}
    for n in range(12, 33):
        if n % 2 != par or n not in P: continue
        for i, z in pos_z(n, P[n]):
            k = min(4, int(8 * i / n + 0.5) / 2)
            bins.setdefault(k, []).append((z * z, (i - 1) / n, i / n, n))
    print("odd n" if par else "even n")
    for k in sorted(bins):
        v = bins[k]
        print("   4i/n~%.1f  mean z^2 %.3f  (i-1)/n %.3f  i/n %.3f  2.9(i/n)^2 %.3f  cnt %d" % (k, sum(a[0] for a in v) / len(v), sum(a[1] for a in v) / len(v), sum(a[2] for a in v) / len(v), sum(2.9 * a[2] ** 2 for a in v) / len(v), len(v)))
