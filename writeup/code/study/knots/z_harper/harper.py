# Model M (random multiplicative function on the squarefree cores of the shifts p - k) vs exact Legendre moments
# at the k ~ p peak band r in [0.9, 1.1]. argv: x1 x2 tag mode  (mode: model | exact)
# model: combinatorics of the shift cores only (no Legendre symbols). exact: Legendre symbols, prime-group bootstrap.
import numpy as np, math, sys, time, json
from sympy import primerange
x1, x2, tag, mode = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
NSAMP = int(sys.argv[5]) if len(sys.argv) > 5 else 100
VAR1 = (len(sys.argv) <= 6)
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); N = len(primes)
cls1 = (primes % 8 == 1)
kmax = int(1.1 * xc) + 1
sq = np.ones(kmax + 1, dtype=bool)
for q in range(2, int(kmax ** 0.5) + 1): sq[q * q::q * q] = False
ks = np.arange(int(0.9 * xc), kmax + 1, dtype=np.int64); ks = ks[(ks % 2 == 1) & sq[ks]]; K = len(ks)
t0 = time.time()
rng = np.random.default_rng(5)
print(tag, mode, "N", N, "N1", int(cls1.sum()), "K", K, flush=True)

def D4stats(S, P):
    # per-column exact identities (unweighted): returns arrays V_col, D4/P^2
    T = (S ** 2 - P) / P
    D4 = S ** 4 + 3 * P ** 2 - 10 * P - 6 * (P - 2) * S ** 2
    return T, D4 / P ** 2

if mode == "model":
    nmax = x2 - int(ks.min()) + 2
    core = np.arange(nmax + 1, dtype=np.int64)
    for q in range(2, int(nmax ** 0.5) + 1):
        q2 = q * q
        for _ in range(40):
            m = core % q2 == 0; m[0] = False
            if not m.any(): break
            core[m] //= q2
    print("core table", round(time.time() - t0), flush=True)
    def moments(cvals, w):
        # signed counts per core, then M2 = sum n_c^2, M4 = sum_g A(g)^2 with A(g) = sum_{c1 c2 ~ g} n_c1 n_c2
        u, inv = np.unique(cvals, return_inverse=True)
        n = np.bincount(inv, weights=w, minlength=len(u))
        keep = n != 0; u = u[keep]; n = n[keep]; U = len(u)
        M2 = float((n ** 2).sum()); M4d = float((n ** 4).sum())
        pc = np.empty(U * U, dtype=np.int64); wgt = np.empty(U * U, dtype=np.float64)
        step = max(1, 1500000 // max(U, 1))
        for i0 in range(0, U, step):
            ui = u[i0:i0 + step]; g = np.gcd.outer(ui, u); blk = (ui[:, None] // g) * (u[None, :] // g)
            pc[i0 * U:(i0 + len(ui)) * U] = blk.ravel(); wgt[i0 * U:(i0 + len(ui)) * U] = np.outer(n[i0:i0 + step], n).ravel()
            del g, blk
        order = np.argsort(pc, kind="stable"); pcs = pc[order]; del pc
        ws = wgt[order]; del wgt, order
        starts = np.concatenate([[0], np.flatnonzero(np.diff(pcs)) + 1]); del pcs
        sums = np.add.reduceat(ws, starts); del ws
        M4 = float((sums ** 2).sum())
        return M2, M4, M4d, U
    out = {}
    for kc in [1, 3, 5, 7]:
        sel = ks[ks % 8 == kc]; sel = rng.choice(sel, size=min(NSAMP, len(sel)), replace=False); sel.sort()
        rows = []
        m1 = 1 if kc % 4 == 1 else -1          # (-1/k)
        two = 1 if kc in (1, 7) else -1       # (2/k)
        for k in sel:
            n = primes - k; ok = n != 0
            s = np.where(n < 0, m1, 1).astype(np.float64)
            c = core[np.abs(n)]
            even = (c % 2 == 0); codd = np.where(even, c // 2, c)
            s2 = s * np.where(even, two, 1)   # variant (ii): 2 fixed per k mod 8, odd cores
            rec = {"k": int(k)}
            for pname, pm in [("p1", cls1 & ok), ("p5", (~cls1) & ok), ("all", ok)]:
                P = int(pm.sum())
                M2, M4, M4d, U = moments(codd[pm], s2[pm])
                rec[pname] = {"P": P, "M2": M2, "M4": M4, "M4diag": M4d, "U": U}
                if pname == "all" and VAR1:
                    M2i, M4i, M4di, Ui = moments(c[pm], s[pm])
                    rec["all_v1"] = {"P": P, "M2": M2i, "M4": M4i, "M4diag": M4di, "U": Ui}
            rows.append(rec)
        out[kc] = rows
        print("k mod 8 =", kc, "done", len(rows), round(time.time() - t0), flush=True)
    json.dump(out, open(f"model_{tag}.json", "w"))
    # summary per class: model V, R4 using the analyze4 conventions (bin means)
    def summ(rows, pname):
        V = []; D = []
        for r in rows:
            d = r[pname]; P = d["P"]; S2 = d["M2"]; S4 = d["M4"]
            V.append((S2 - P) / P); D.append((S4 + 3 * P ** 2 - 10 * P - 6 * (P - 2) * S2) / P ** 2)
        V = np.mean(V); D = np.mean(D); return V, D - 3 * V * V
    print("MODEL summary (V, R4) per k mod 8 and prime class [variant ii: 2 fixed]; all_v1 = variant i")
    for kc in [1, 3, 5, 7]:
        line = f"k={kc} mod 8:"
        for pname in (["p1", "p5", "all", "all_v1"] if VAR1 else ["p1", "p5", "all"]):
            V, R4 = summ(out[kc], pname); line += f"  {pname}: V={V:+.3f} R4={R4:+.3f}"
        print(line)
    for kc4, pair in [(1, (1, 5)), (3, (3, 7))]:
        line = f"k={kc4} mod 4:"
        for pname in (["p1", "p5", "all", "all_v1"] if VAR1 else ["p1", "p5", "all"]):
            V, R4 = summ(out[pair[0]] + out[pair[1]], pname); line += f"  {pname}: V={V:+.3f} R4={R4:+.3f}"
        print(line)
else:
    # exact Legendre table L[p, k] = (p/k) via Euler table mod p ((k/p) = (p/k), p = 1 mod 4)
    L = np.zeros((N, K), dtype=np.int8)
    for i, p in enumerate(primes):
        p = int(p); tab = np.full(p, -1, dtype=np.int8); tab[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1; tab[0] = 0
        L[i] = tab[ks % p]
    print("L done", round(time.time() - t0), flush=True)
    G = 16; grp = rng.integers(0, G, N)
    SG = np.zeros((2, G, K)); PG = np.zeros((2, G, K))
    for i in range(N):
        a = 0 if cls1[i] else 1
        SG[a, grp[i]] += L[i]; PG[a, grp[i]] += (L[i] != 0)
    def stats(ksel, pcls):
        a = {"p1": [0], "p5": [1], "all": [0, 1]}[pcls]
        S = SG[a][:, :, ksel].sum(0); P = PG[a][:, :, ksel].sum(0)   # G x K'
        def one(w):
            Sw = (w[:, None] * S).sum(0); W2 = (w[:, None] ** 2 * P).sum(0); W4 = (w[:, None] ** 4 * P).sum(0)
            S3 = (w[:, None] ** 3 * S).sum(0)
            D4 = Sw ** 4 - W4 - 3 * (W2 ** 2 - W4) - 6 * (W2 * Sw ** 2 - 2 * Sw * S3 + 2 * W4 - W2 ** 2)
            V = np.mean((Sw ** 2 - W2) / W2); D = np.mean(D4 / W2 ** 2)
            return np.array([V, D - 3 * V * V])
        m = one(np.ones(G)); B = np.array([one(np.bincount(rng.integers(0, G, G), minlength=G).astype(float)) for _ in range(200)])
        return m, B.std(0)
    res = {}
    print("EXACT (V, R4) +- prime-bootstrap s.e., all k in band")
    for name, msk in [("k1mod8", ks % 8 == 1), ("k5mod8", ks % 8 == 5), ("k3mod8", ks % 8 == 3), ("k7mod8", ks % 8 == 7),
                      ("k1mod4", ks % 4 == 1), ("k3mod4", ks % 4 == 3)]:
        ksel = np.where(msk)[0]; line = f"{name} (n_k={len(ksel)}):"
        for pcls in ["p1", "p5", "all"]:
            m, s = stats(ksel, pcls); res[f"{name}_{pcls}"] = [float(m[0]), float(s[0]), float(m[1]), float(s[1])]
            line += f"  {pcls}: V={m[0]:+.3f}({s[0]:.3f}) R4={m[1]:+.3f}({s[1]:.3f})"
        print(line)
    json.dump(res, open(f"exact_{tag}.json", "w"))
print("done", round(time.time() - t0))
