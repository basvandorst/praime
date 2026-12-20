from laws import *
H = load("hist_test.txt"); Ht = load("hist_train.txt")
for HH, ns in ((Ht, range(18, 25)), (H, range(25, 31))):
    for n in ns:
        ci, cb = irr_w(HH[n]), base_w(HH[n], n)
        N = sum(ci.values()); T = sum(cb.values())
        zs = [fourier_z2(ci, cb, n, m)[0] for m in range(3, 13)]
        mean_i = sum(w * v for w, v in ci.items()) / N; mean_b = sum(w * v for w, v in cb.items()) / T
        var_b = sum(w * w * v for w, v in cb.items()) / T - mean_b ** 2
        var_i = sum(w * w * v for w, v in ci.items()) / N - mean_i ** 2
        zmean = (mean_i - mean_b) / sqrt(var_b / N)
        prof = []
        for w in range(3, n + 2, 2):
            e = N * cb[w] / T
            if e >= 20: prof.append("%+.1f" % ((ci[w] - e) / sqrt(e)))
        print(n, "G1 z2", " ".join("%.1f" % z for z in zs), "| zmean %.2f var_i-var_b %.4f" % (zmean, var_i - var_b), "|", " ".join(prof))
