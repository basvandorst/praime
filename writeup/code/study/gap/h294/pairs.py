"""h294: (k,j) pair-correlation structure of the narrow-passage sum.
Five registered relations, null = permute (|B|,sign) labels within each k."""
import sys, os, math, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'h280'))
import numpy as np
from passlib import block_passages

SEED = 29400

def passages(Y):
    d = block_passages(Y, 1.0)
    nar = d['narrow']
    k = d['k'][nar].astype(np.int64); n = d['n'][nar].astype(np.int64)
    j = d['j'][nar].astype(np.int64); B = d['B'][nar].astype(np.float64)
    L = n + j / k
    c0 = np.mod(2.0 * np.sqrt(Y * L), 1.0)
    return k, n, j, B, c0, d

def rel_pairs(k, n, j, c0, K0):
    """Return dict relation -> (idx_a, idx_b) arrays of pair endpoints."""
    N = len(k)
    out = {}
    # R2: equal k, |j - j'| = 1
    a, b = [], []
    order = np.lexsort((j, k))
    for t in range(len(order) - 1):
        p, q = order[t], order[t + 1]
        if k[p] == k[q] and abs(int(j[p]) - int(j[q])) == 1:
            a.append(p); b.append(q)
    out['R2_eqk_adjj'] = (np.array(a, dtype=np.int64), np.array(b, dtype=np.int64))
    # R1: |k - k'| = 1 (all j) -- capped by construction, invariance checked separately
    a, b = [], []
    byk = {}
    for i in range(N): byk.setdefault(int(k[i]), []).append(i)
    for kk in byk:
        if kk + 1 in byk:
            for p in byk[kk]:
                for q in byk[kk + 1]:
                    a.append(p); b.append(q)
    out['R1_adjk'] = (np.array(a, dtype=np.int64), np.array(b, dtype=np.int64))
    # R3: Farey neighbours |k j' - k' j| = 1, k != k'
    a, b = [], []
    for p in range(N):
        for q in range(p + 1, N):
            if k[p] != k[q] and abs(int(k[p]) * int(j[q]) - int(k[q]) * int(j[p])) == 1:
                a.append(p); b.append(q)
    out['R3_farey'] = (np.array(a, dtype=np.int64), np.array(b, dtype=np.int64))
    # R4: |j/k - j'/k'| <= 1/(2 K0), k != k'
    r = j / k
    a, b = [], []
    tol = 1.0 / (2.0 * K0)
    ordr = np.argsort(r)
    for t in range(len(ordr)):
        p = ordr[t]
        for u in range(t + 1, len(ordr)):
            q = ordr[u]
            if r[q] - r[p] > tol: break
            if k[p] != k[q]: a.append(p); b.append(q)
    out['R4_ratio'] = (np.array(a, dtype=np.int64), np.array(b, dtype=np.int64))
    # R5: circular |c0 - c0'| <= 0.02
    a, b = [], []
    ordc = np.argsort(c0)
    for t in range(len(ordc)):
        p = ordc[t]
        for u in range(t + 1, len(ordc)):
            q = ordc[u]
            if c0[q] - c0[p] > 0.02: break
            a.append(p); b.append(q)
    # wrap-around
    for t in range(len(ordc)):
        p = ordc[t]
        if c0[p] < 0.02:
            for u in range(len(ordc) - 1, -1, -1):
                q = ordc[u]
                if 1.0 - c0[q] + c0[p] > 0.02: break
                a.append(p); b.append(q)
    out['R5_phase'] = (np.array(a, dtype=np.int64), np.array(b, dtype=np.int64))
    return out

def stats(s, mag, pr):
    ia, ib = pr
    if len(ia) == 0: return None, None
    return float((s[ia] * s[ib]).mean()), float(np.corrcoef(mag[ia], mag[ib])[0, 1]) if len(ia) > 2 else None

def within_k_perm(k, B, rng):
    """Permute (|B|, sign) labels within each k: preserves per-k multiset of |B| AND sign rate."""
    out = B.copy()
    for kk in np.unique(k):
        idx = np.where(k == kk)[0]
        perm = rng.permutation(len(idx))
        out[idx] = B[idx][perm]
    return out

def run(Ys, nshuf=400, tag=""):
    rng = np.random.default_rng(SEED)
    agg = {}
    per_Y = []
    for Y in Ys:
        k, n, j, B, c0, d = passages(Y)
        K0 = 1.1447 * Y ** (1 / 6)
        prs = rel_pairs(k, n, j, c0, K0)
        s = np.sign(B); mag = np.abs(B)
        # magnitude centred per k
        magc = mag.copy()
        for kk in np.unique(k):
            idx = np.where(k == kk)[0]; magc[idx] = mag[idx] - np.median(mag[idx])
        row = {"Y": int(Y), "n_narrow": int(len(k)), "n_k": int(len(np.unique(k)))}
        for name, pr in prs.items():
            rs, rm = stats(s, magc, pr)
            nullv = []
            for _ in range(nshuf):
                Bp = within_k_perm(k, B, rng)
                sp = np.sign(Bp)
                ia, ib = pr
                nullv.append(float((sp[ia] * sp[ib]).mean()) if len(ia) else 0.0)
            nullv = np.array(nullv)
            nm, nsd = float(nullv.mean()), float(nullv.std(ddof=1))
            z = (rs - nm) / nsd if (rs is not None and nsd > 1e-12) else None
            nu = 2.0 * len(pr[0]) / len(k) if len(k) else 0.0
            row[name] = {"n_pairs": int(len(pr[0])), "rho_s": rs, "rho_m": rm,
                         "null_mean": nm, "null_sd": nsd, "z": z, "nu": nu,
                         "invariant": bool(nsd <= 1e-12)}
            agg.setdefault(name, {"ss": [], "np": [], "nu": []})
            if rs is not None:
                agg[name]["ss"].append((rs, len(pr[0]))); agg[name]["nu"].append(nu)
        per_Y.append(row)
        print(tag, Y, {nm2: (round(row[nm2]["rho_s"],4) if row[nm2]["rho_s"] is not None else None,
                             round(row[nm2]["z"],2) if row[nm2]["z"] is not None else "inv",
                             row[nm2]["n_pairs"]) for nm2 in prs})
    pooled = {}
    for name, v in agg.items():
        tot = sum(w for _, w in v["ss"])
        pooled[name] = {"rho_s_pooled": sum(r * w for r, w in v["ss"]) / tot if tot else None,
                        "n_pairs_total": int(tot),
                        "nu_mean": float(np.mean(v["nu"])) if v["nu"] else None}
    return per_Y, pooled

if __name__ == "__main__":
    which = sys.argv[1]
    rnd = random.Random(SEED)
    if which == "main":
        Ys = [rnd.randrange(10**9, 12 * 10**8) for _ in range(12)] + \
             [rnd.randrange(10**10, 12 * 10**9) for _ in range(12)]
        per_Y, pooled = run(Ys, 400, "main")
        json.dump({"per_Y": per_Y, "pooled": pooled, "seed": SEED},
                  open("pairs_main.json", "w"), indent=1)
        print("\nPOOLED:", json.dumps(pooled, indent=1))
