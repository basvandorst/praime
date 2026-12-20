from laws import *
H = load("hist_train.txt"); H.update(load("hist_test.txt"))
for n in range(18, 29):
    ci, cb = irr_w(H[n]), base_w(H[n], n)
    N = sum(ci.values()); T = sum(cb.values())
    M = defaultdict(int); Q = defaultdict(int)
    for (w, b), v in H[n]["M"].items(): M[w] += v
    for (w, b), v in H[n]["Q"].items(): Q[w] += v
    row = []
    for w in range(3, 16, 2):
        e = N * cb[w] / T
        beta = ci[w] / e - 1
        mw = M[w] / Q[w] if Q[w] else 0
        row.append("w%d: b%+.3f m%+.3f" % (w, beta, mw))
    print(n, "  ".join(row))
