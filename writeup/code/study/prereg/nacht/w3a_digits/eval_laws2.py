import sys, json
from math import comb, sqrt
from collections import defaultdict
from validate_counts import formula

def s_hist_dp(n):
    st = {(1, 0, 1): 1}
    for pos in range(1, n + 1):
        ns = defaultdict(int)
        for (par, b, last), v in st.items():
            for bit in ((1,) if pos == n else (0, 1)):
                ns[(par ^ bit, b + (last & bit), bit)] += v
        st = ns
    W = defaultdict(int); B = defaultdict(int)
    return st

def baselines(n):
    W = defaultdict(int)
    for k in range(0, n):
        if (k + 2) % 2: W[k + 2] += comb(n - 1, k)
    B = defaultdict(int)
    for (par, b, last), v in s_hist_dp(n).items():
        if par == 1: B[b] += v
    return W, B

def read_big(fn):
    D = {"W": {}, "B": {}, "POS": {}, "C": {}, "F": defaultdict(dict)}
    n = N = None
    for line in open(fn):
        q = line.split()
        n = int(q[0])
        if q[1] == "N": N = int(q[2])
        elif q[1] in ("W", "B", "POS", "C"): D[q[1]][int(q[2])] = int(q[3])
        elif q[1].startswith("F"): D["F"][int(q[1][1:])][int(q[2])] = int(q[3])
    return n, N, D

def chi_cells(ci, cb, lo=None, hi=None):
    N = sum(ci.values()); T = sum(cb.values()); fpc = 1 - N / T
    x = d = 0
    for w in cb:
        if lo is not None and (w < lo or w > hi): continue
        e = N * cb[w] / T
        if e < 20: continue
        x += (ci.get(w, 0) - e) ** 2 / (e * fpc); d += 1
    return x, d

def run(files, pred_fn):
    pred = json.load(open(pred_fn))
    res = []
    x1 = x2 = True; y2z = y2p = 0; rw = [0, 0]; rb = [0, 0]
    for fn in files:
        n, N, D = read_big(fn)
        assert N == formula(n), n
        assert sum(D["POS"].values()) == sum(w * v for w, v in D["W"].items()), n
        assert sum(D["W"].values()) == N and sum(D["B"].values()) == N
        pw = pred["window10"][str(n)]
        mism = sum(1 for u, v in pw.items() if D["C"].get(int(u), 0) != v) + sum(1 for u in D["C"] if str(u) not in pw)
        res.append(("X1 window mod t^10 exact, n=%d" % n, mism == 0, "%d of %d classes differ" % (mism, len(pw))))
        for k, byn in pred["fold"].items():
            pk = byn[str(n)]
            mism = sum(1 for u, v in pk.items() if D["F"][int(k)].get(int(u), 0) != v) + sum(1 for u in D["F"][int(k)] if str(u) not in pk)
            res.append(("X2 digit parity mod %s positions exact, n=%d" % (k, n), mism == 0, "%d of %d patterns differ" % (mism, len(pk))))
        for i in range(2, n // 2 + 1):
            z = (D["POS"][i] - N / 2) / sqrt(N / 4)
            y2z += z * z; y2p += (i - 1) / n
        W, B = baselines(n)
        x, d = chi_cells(D["W"], W, 9, n - 6); rw[0] += x; rw[1] += d
        x, d = chi_cells(D["B"], B); rb[0] += x; rb[1] += d
    res.append(("Y2 single-digit ratio in [0.4, 2.2]", 0.4 <= y2z / y2p <= 2.2, "%.3f" % (y2z / y2p)))
    res.append(("Y3a weight mid chi2/dof >= 1.0", rw[0] / rw[1] >= 1.0, "%.3f (dof %d)" % (rw[0] / rw[1], rw[1])))
    res.append(("Y3b b11 chi2/dof >= 1.2", rb[0] / rb[1] >= 1.2, "%.3f (dof %d)" % (rb[0] / rb[1], rb[1])))
    for name, ok, val in res:
        print("%-48s %s  %s" % (name, "PASS" if ok else "FAIL", val))

if __name__ == "__main__":
    run(sys.argv[2:], sys.argv[1])
