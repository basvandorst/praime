from laws import *
P = load_pos("hist_train.txt"); P.update(load_pos("hist_test.txt")); P.update(load_pos("hist_32.txt"))
for n in range(8, 33, 2):
    if n not in P: continue
    N = formula(n); h = n // 2
    T = 2 ** (n - 2) - 2 ** (h - 2)
    e = N * 2 ** (n - 3) / T if h % 2 else N / 2
    d = P[n][h] - e
    s = 2 ** (n / 2) / n
    print("n=%d m=%d  delta_mid %+9.1f  /s %+7.3f  z %+6.2f   delta_(m-1) %+8.1f /s %+6.2f  N(m)/2 = %.1f" % (n, h, d, d / s, d / sqrt(N / 4), P[n][h - 1] - (N * 2 ** (n - 3) / T if (h - 1) % 2 else N / 2), (P[n][h - 1] - (N * 2 ** (n - 3) / T if (h - 1) % 2 else N / 2)) / s, formula(h) / 2))
