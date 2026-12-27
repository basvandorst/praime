"""h275: exact Walsh transform of theta_n over F_q, and the cascade's predicted value.
All arithmetic exact: character sums are carried as integer count vectors in Z[omega_p]."""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from field import Fq

def all_tuples(F, n):
    """array (q^n, n) of all b, coordinate 0 = b_1."""
    q = F.q
    idx = np.arange(q ** n)
    out = np.empty((q ** n, n), dtype=np.int64)
    for i in range(n):
        out[:, i] = (idx // q ** i) % q
    return out

def theta_vals(F, B):
    """f(b) = c_{n+1} for every row b of B, vectorised. c_k = -sum_{i<=min(k,n)} b_i c_{k-i}."""
    q, n = F.q, B.shape[1]
    one = F.one()
    C = [np.full(B.shape[0], one, dtype=np.int64)]              # c_0 = 1
    for k in range(1, n + 2):
        acc = np.zeros(B.shape[0], dtype=np.int64)
        for i in range(1, min(k, n) + 1):
            acc = F.ADD[acc, F.MUL[B[:, i - 1], C[k - i]]]
        C.append(F.SUB[0, acc])
    return C[n + 1]

def canon(counts, p):
    """integer count vector over omega_p^t -> canonical coefficient tuple (sum omega^t = 0)."""
    last = counts[p - 1]
    return tuple(int(counts[t] - last) for t in range(p - 1))

def walsh_brute(F, n, B, FV, y):
    """exact W(y) as a canonical element of Z[omega_p], plus |W|^2 as an exact integer."""
    q, p = F.q, F.p
    inner = np.zeros(B.shape[0], dtype=np.int64)
    for i in range(n):
        inner = F.ADD[inner, F.MUL[np.int64(y[i]), B[:, i]]]
    e = F.TR[F.SUB[FV, inner]]
    counts = np.bincount(e, minlength=p).astype(object)
    # |W|^2 = sum_d (sum_t N_t N_{t+d}) omega^d ; rational iff C_1 = ... = C_{p-1}
    Cd = [int(sum(int(counts[t]) * int(counts[(t + d) % p]) for t in range(p))) for d in range(p)]
    rational = len(set(Cd[1:])) <= 1
    mod2 = Cd[0] - Cd[1] if rational and p > 1 else None
    return canon(counts, p), mod2, rational

def A_coeff(F, n, j, b):
    """coefficient of b_j in theta (theta is linear in b_j for j > (n+1)/2): f(b|_{b_j=1}) - f(b|_{b_j=0})."""
    b0 = list(b); b0[j - 1] = 0
    b1 = list(b); b1[j - 1] = F.one()
    M = np.array([b0, b1], dtype=np.int64)
    v = theta_vals(F, M)
    return int(F.SUB[v[1], v[0]])

def walsh_cascade(F, n, y):
    """predicted W(y): triangular solve on b_1..b_m, then (n odd) one Gauss sum."""
    q, p, m = F.q, F.p, n // 2
    b = [0] * n
    for k in range(1, m + 1):
        j = n + 1 - k
        # A_j(b_1..b_k) = 2 b_k + P_k(b_1..b_{k-1}); solve A_j = y_j for b_k
        b[k - 1] = 0
        Pk = A_coeff(F, n, j, b)                      # = P_k, since b_k = 0 here
        rhs = int(F.SUB[np.int64(y[j - 1]), np.int64(Pk)])
        b[k - 1] = int(F.MUL[F.INV2, rhs])
    if n % 2 == 0:
        M = np.array([b], dtype=np.int64)
        fv = int(theta_vals(F, M)[0])
        inner = 0
        for i in range(n):
            inner = int(F.ADD[inner, F.MUL[np.int64(y[i]), np.int64(b[i])]])
        t = int(F.TR[F.SUB[fv, inner]])
        counts = [0] * p
        counts[t] = q ** m
        return tuple(int(counts[s] - counts[p - 1]) for s in range(p - 1))
    mid = (n + 1) // 2
    rows = []
    for u in range(q):
        bb = list(b); bb[mid - 1] = u
        rows.append(bb)
    M = np.array(rows, dtype=np.int64)
    fv = theta_vals(F, M)
    inner = np.zeros(q, dtype=np.int64)
    for i in range(n):
        inner = F.ADD[inner, F.MUL[np.int64(y[i]), M[:, i]]]
    e = F.TR[F.SUB[fv, inner]]
    counts = np.bincount(e, minlength=p) * (q ** m)
    return tuple(int(counts[s] - counts[p - 1]) for s in range(p - 1))

def test(q, n, ys=None, label=""):
    F = Fq(q)
    B = all_tuples(F, n)
    FV = theta_vals(F, B)
    Y = B if ys is None else ys
    bad_form = bad_bent = bad_rat = 0
    mods = set()
    for r in range(Y.shape[0]):
        y = Y[r]
        wb, m2, rat = walsh_brute(F, n, B, FV, y)
        if not rat:
            bad_rat += 1
        else:
            mods.add(m2)
            if m2 != q ** n:
                bad_bent += 1
        if F.INV2 is not None:
            if walsh_cascade(F, n, list(int(v) for v in y)) != wb:
                bad_form += 1
    return {"q": q, "n": n, "label": label, "n_y": int(Y.shape[0]),
            "form_failures": bad_form, "bent_failures": bad_bent,
            "nonrational": bad_rat, "modsq_values": sorted(mods), "q^n": q ** n}

if __name__ == "__main__":
    batch = [(3, 2), (3, 3), (3, 4), (3, 5), (5, 2), (5, 3), (7, 2), (7, 3), (9, 2), (9, 3)]
    res = []
    for q, n in batch:
        r = test(q, n, label="registered P4/P5")
        res.append(r)
        print("q=%-2d n=%d  y=%-6d form_fail=%d bent_fail=%d nonrational=%d |W|^2 in %s"
              % (q, n, r["n_y"], r["form_failures"], r["bent_failures"],
                 r["nonrational"], r["modsq_values"]))
    json.dump(res, open("walsh_main.json", "w"), indent=1)
