import random
import time
import numpy as np
from math import gcd, isqrt, log, sqrt

def is_prime(n):
    if n < 2 or n % 2 == 0: return n == 2
    for d in range(3, isqrt(n) + 1, 2):
        if n % d == 0: return False
    return True

def kronecker_p(D, p):
    if p == 2:
        r = D & 7
        return 0 if (r & 1) == 0 else (1 if r in (1, 7) else -1)
    a = D % p
    if a == 0: return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r

def lucas_V(P, k, mod):
    """Exacte O(log k) Lucas-keten V_k(P, 1) mod N."""
    v0, v1 = 2, P % mod
    for bit in bin(k)[2:]:
        if bit == '1':
            v0, v1 = (v0 * v1 - P) % mod, (v1 * v1 - 2) % mod
        else:
            v0, v1 = (v0 * v0 - 2) % mod, (v0 * v1 - P) % mod
    return v0

def montgomery_xN(N, x0=5):
    """Projectieve Montgomery-ladder [N]P op y^2 = x^3 + 6x^2 + x (A24 = 2) mod N."""
    X0, Z0 = 1, 0
    X1, Z1 = x0 % N, 1
    for bit in bin(N)[2:]:
        if bit == '0':
            # (R0, R1) = (2*R0, R0+R1)
            u = ((X0 - Z0) * (X1 + Z1)) % N
            v = ((X0 + Z0) * (X1 - Z1)) % N
            X1 = ((u + v) * (u + v)) % N
            Z1 = (x0 * (u - v) * (u - v)) % N
            t1 = ((X0 + Z0) * (X0 + Z0)) % N
            t2 = ((X0 - Z0) * (X0 - Z0)) % N
            d = (t1 - t2) % N
            X0 = (t1 * t2) % N
            Z0 = (d * (t2 + 2 * d)) % N
        else:
            u = ((X0 - Z0) * (X1 + Z1)) % N
            v = ((X0 + Z0) * (X1 - Z1)) % N
            X0 = ((u + v) * (u + v)) % N
            Z0 = (x0 * (u - v) * (u - v)) % N
            t1 = ((X1 + Z1) * (X1 + Z1)) % N
            t2 = ((X1 - Z1) * (X1 - Z1)) % N
            d = (t1 - t2) % N
            X1 = (t1 * t2) % N
            Z1 = (d * (t2 + 2 * d)) % N
    g = gcd(Z0, N)
    if 1 < g < N or Z0 == 0:
        return 0.5
    return ((X0 * pow(Z0, -1, N)) % N) / N

def cf_mean_log(D, steps=40):
    a0 = a = isqrt(D)
    m, d = 0, 1
    acc = 0.0
    cnt = 0
    for _ in range(steps):
        m = d * a - m
        d = (D - m * m) // d
        if d == 0: break
        a = (a0 + m) // d
        acc += log(a)
        cnt += 1
    return acc / max(1, cnt)

def egcd(a, b):
    or_, r, os, s, ot, t = a, b, 1, 0, 0, 1
    while r:
        q = or_ // r
        or_, r = r, or_ - q * r
        os, s = s, os - q * s
        ot, t = t, ot - q * t
    return (-or_, -os, -ot) if or_ < 0 else (or_, os, ot)

def reduce_f(a, b, c, D):
    while True:
        if a > c or (a == c and b < 0): a, b, c = c, -b, a
        if -a < b <= a and (a < c or (a == c and b >= 0)): return (a, b, c)
        bn = ((b + a) % (2 * a)) - a
        if bn == -a: bn = a
        c = (bn * bn - D) // (4 * a); b = bn

def compose_f(f1, f2, D):
    a1, b1, c1 = f1; a2, b2, c2 = f2
    s, n = (b1 + b2) // 2, (b2 - b1) // 2
    d1, y1, x1 = egcd(a2, a1)
    d, y2, x2 = egcd(s, d1)
    v1, v2 = a1 // d, a2 // d
    a3 = v1 * v2
    r = (-x2 * y1 * n - y2 * c2) % v1
    b3 = b2 + 2 * v2 * r
    return reduce_f(a3, b3, (b3 * b3 - D) // (4 * a3), D)

SMALL_P = [p for p in range(2, 310) if is_prime(p)]
SPLIT_3 = [p for p in SMALL_P if p >= 7 and (p & 3) == 3]
FEAT_NAMES = [
    "L50_-20N", "L300_-20N", "L300_-4N", "chi_2pt",
    "Ferm_2", "Ferm_5", "Quint_2", "Pop_F2",
    "Lucas_3", "Lucas_5", "EC_Mont", "CF_sqrtN",
    "CF_sqrt5N", "Cl_g5_id"
]

def extract_all_14(N):
    D20 = -20 * N
    D4  = -4 * N
    # 1-4: Dirichlet / Weil L-families + 2-pt prime correlation
    l50 = l300 = l4 = 0.0
    chis_60 = []
    for p in SMALL_P:
        c20 = kronecker_p(D20, p)
        c4  = kronecker_p(D4, p)
        if c20 != 0:
            v = log(p / (p - c20))
            l300 += v
            if p <= 50: l50 += v
        if c4 != 0:
            l4 += log(p / (p - c4))
        if p <= 60:
            chis_60.append((p, c20))
    c2pt = 0.0
    for i in range(len(chis_60)):
        p1, x1 = chis_60[i]
        for j in range(i + 1, len(chis_60)):
            p2, x2 = chis_60[j]
            c2pt += (x1 * x2) / sqrt(p1 * p2)

    # 5-8: Fermat / Quintic / Hamming weight
    f2 = pow(2, (N - 1) // 2, N)
    f5 = pow(5, (N - 1) // 2, N)
    q2 = pow(2, (N - 1) // 5 if N % 5 == 1 else (N + 1) // 5, N)
    pop_f2 = ((f2 * f2) % N).bit_count() / N.bit_length()

    # 9-11: Lucas (Williams p+1) + Elliptic Curve [N]P
    luc3 = lucas_V(3, N, N) / N
    luc5 = lucas_V(5, N, N) / N
    ec_x = montgomery_xN(N, x0=5)

    # 12-13: Continued fractions of sqrt(N) & sqrt(5N)
    cf1 = cf_mean_log(N, 40)
    cf5 = cf_mean_log(5 * N, 40)

    # 14: 12-step Cl(-20N) squared-prime genus walk
    cg5, cid = reduce_f(5, 0, N, D20), (1, 0, 5 * N)
    acc = 0.0; st = 0
    for p in SPLIT_3:
        if kronecker_p(D20, p) != 1: continue
        r = pow(D20 % p, (p + 1) // 4, p)
        if (r & 1) != 0: r = p - r
        fp = reduce_f(p, r, (r * r - D20) // (4 * p), D20)
        fp2 = compose_f(fp, fp, D20)
        cg5 = compose_f(cg5, fp2, D20)
        cid = compose_f(cid, fp2, D20)
        if st >= 4: acc += log(cg5[0]) - log(cid[0])
        st += 1
        if st == 12: break

    return [l50, l300, l4, c2pt, f2/N, f5/N, q2/N, pop_f2, luc3, luc5, ec_x, cf1, cf5, acc/8.0]

def auc_mann_whitney(scores, y):
    pos = np.sort(scores[y == 1])
    neg = np.sort(scores[y == 0])
    i1 = np.searchsorted(neg, pos, side='left')
    i2 = np.searchsorted(neg, pos, side='right')
    return float((np.sum(i1) + 0.5 * np.sum(i2 - i1)) / (len(pos) * len(neg)))

def cv5_ridge_auc(X, y, quad=False, lam=20.0):
    n, d = X.shape
    # Standardize
    mu = X.mean(axis=0); sd = X.std(axis=0) + 1e-12
    Z = (X - mu) / sd
    if quad:
        cols = [Z]
        for i in range(d):
            for j in range(i, d):
                cols.append((Z[:, i] * Z[:, j])[:, None])
        Z = np.hstack(cols)
    Z = np.hstack([np.ones((n, 1)), Z])
    preds = np.zeros(n)
    idx = np.arange(n)
    for fold in range(5):
        te = (idx % 5 == fold); tr = ~te
        A = Z[tr].T @ Z[tr] + lam * np.eye(Z.shape[1])
        w = np.linalg.solve(A, Z[tr].T @ y[tr])
        preds[te] = Z[te] @ w
    return auc_mann_whitney(preds, y)

def build_balanced_dataset(seed, n_per_class=200):
    rng = random.Random(seed)
    # Alle priemen == 1 mod 4 -> N altijd == 1 mod 4; 50/50 N == 1 vs 4 mod 5!
    p1, p4, p2, p3 = [], [], [], []
    cand = 1000001 + rng.randint(0, 500000) * 4
    need = 2 * n_per_class  # fix: indices lopen tot 1.5*n_per_class (p1[n_per_class+i], p2[half+2i+1])
    while min(len(p1), len(p4), len(p2), len(p3)) < need:
        if is_prime(cand):
            r5 = cand % 5
            if r5 == 1 and len(p1) < need: p1.append(cand)
            elif r5 == 4 and len(p4) < need: p4.append(cand)
            elif r5 == 2 and len(p2) < need: p2.append(cand)
            elif r5 == 3 and len(p3) < need: p3.append(cand)
        cand += 4
    for arr in (p1, p4, p2, p3): rng.shuffle(arr)
    half = n_per_class // 2
    # Klasse +1: half N=1 mod 5 (p1*p1), half N=4 mod 5 (p1*p4)
    N_pos = [p1[2*i]*p1[2*i+1] for i in range(half)] + [p1[n_per_class+i]*p4[i] for i in range(half)]
    # Klasse -1: half N=1 mod 5 (p2*p3), half N=4 mod 5 (p2*p2)
    N_neg = [p2[i]*p3[i] for i in range(half)] + [p2[half+2*i]*p2[half+2*i+1] for i in range(half)]
    X = np.array([extract_all_14(N) for N in N_pos + N_neg], dtype=np.float64)
    y = np.array([1]*len(N_pos) + [0]*len(N_neg), dtype=np.int32)
    return X, y

if __name__ == "__main__":
    t0 = time.time()
    print("=== BIG BANG 14-FAMILY RSA LEAK SWEEP ===")
    all_z = np.zeros((3, len(FEAT_NAMES)))
    for s_idx, seed in enumerate((101, 202, 303)):
        X, y = build_balanced_dataset(seed, n_per_class=200)
        # Individuele z-scores
        for j in range(len(FEAT_NAMES)):
            a, b = X[y == 1, j], X[y == 0, j]
            z = (a.mean() - b.mean()) / sqrt(a.var()/len(a) + b.var()/len(b) + 1e-18)
            all_z[s_idx, j] = z
        auc_lin  = cv5_ridge_auc(X, y, quad=False, lam=15.0)
        auc_quad = cv5_ridge_auc(X, y, quad=True,  lam=80.0)
        best_j = int(np.argmax(np.abs(all_z[s_idx])))
        print(f"Seed {seed}: LinAUC={auc_lin:.4f} QuadAUC={auc_quad:.4f}")
        print(f"  top: {FEAT_NAMES[best_j]} z={all_z[s_idx, best_j]:+.2f}")

    comb_z = all_z.sum(axis=0) / sqrt(3.0)
    print("\n--- GEKOPPELDE Z-SCORE (1200 SEMIPRIEMEN) ---")
    for nm, zc in sorted(zip(FEAT_NAMES, comb_z), key=lambda t: -abs(t[1]))[:6]:
        print(f"  {nm:11s}: z_comb = {zc:+.2f} sigma")
    print(f"Klaar in {time.time() - t0:.2f}s (drempel: |z|>3.5 & AUC>0.55)")
