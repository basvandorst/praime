import cmath
from collections import defaultdict
def load(fn):
    H = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    for line in open(fn):
        p = line.split()
        if len(p) == 5:
            H[int(p[0])][p[1]][(int(p[2]), int(p[3]))] += int(p[4])
    return H
def classes(h, key, m):
    c = defaultdict(int)
    for (w, b), v in h.items():
        c[key(w, b) % m] += v
    return c
KEYS = {"w": lambda w, b: w, "b11": lambda w, b: b, "runs": lambda w, b: w - b}
def chi2_irr(H, n, key, m):
    S, I = H[n]["S"], H[n]["I"]
    cs, ci = classes(S, KEYS[key], m), classes(I, KEYS[key], m)
    tS, tI = sum(cs.values()), sum(ci.values())
    corr = 1 - tI / tS
    x, dof = 0.0, 0
    for r in cs:
        e = tI * cs[r] / tS
        if e > 0:
            x += (ci[r] - e) ** 2 / e; dof += 1
    return x / corr, dof - 1
def chi2_mu(H, n, key, m):
    M, Q = H[n]["M"], H[n]["Q"]
    cm, cq = classes(M, KEYS[key], m), classes(Q, KEYS[key], m)
    x = sum(cm[r] ** 2 / cq[r] for r in cq if cq[r] > 0)
    return x, sum(1 for r in cq if cq[r] > 0)
