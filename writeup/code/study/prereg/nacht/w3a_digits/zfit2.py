from math import comb, sqrt
from validate_counts import formula
SBAR = 0.75 * (7 / 8) ** 2 * (15 / 16) ** 3

def table2(fn):
    T = {}
    for line in open(fn):
        q = line.split()
        if len(q) < 12: continue
        T[(int(q[0]), int(q[1]))] = dict(total=int(q[3]), irr=int(q[5]), sqf=int(q[7]), mu=int(q[9]), nosmall=int(q[11]))
    return T

def cell(n, w, r):
    N = formula(n)
    Tn = 2 ** (n - 2) - (2 ** (n // 2 - 2) if n % 2 == 0 else 0)
    cb = comb(n - 1, w - 2) - (comb(n // 2 - 1, w - 2) if n % 2 == 0 else 0)
    e = N * cb / Tn
    b = r["irr"] / e - 1
    m = r["mu"] / r["sqf"]
    lam = r["nosmall"] / r["total"] / SBAR - 1
    pred = (1 + lam) * (1 - m) - 1
    sig = sqrt(2 / e + 2 / r["sqf"])
    return b, m, lam, pred, sig
