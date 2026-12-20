import random
from gf import Field, trim, padd, pmul, pmod, pdivmod, pgcd, monic, deriv, omega, lam, compose
from c5 import sqrtpoly, resR, inv_mod, irreducibles

def rad_mod(K, R):
    dR = deriv(R)
    if not dR:
        return pmul(K, R, R)
    rad = pdivmod(K, R, pgcd(K, R, dR))[0]
    return pdivmod(K, pmul(K, R, R), rad)[0]

def features(K, F, M):
    k = len(F) - 1
    v = [k & 1] + [(F[k - 1] >> i) & 1 for i in range(K.r)]
    if len(M) > 1:
        iv = inv_mod(K, F, M)
        if iv is None:
            return None
        g = pmod(K, pmul(K, deriv(F), iv), M)
        for i in range(len(M) - 1):
            c = g[i] if i < len(g) else 0
            v += [(c >> b) & 1 for b in range(K.r)]
    return v

def solve(rows):
    n = len(rows[0][0])
    piv = {}
    incons = 0
    for v, y in rows:
        x = sum(b << i for i, b in enumerate(v)) | (y << n)
        for i in range(n):
            if (x >> i) & 1:
                if i in piv:
                    x ^= piv[i]
                else:
                    piv[i] = x
                    break
        else:
            if (x >> n) & 1:
                incons += 1
    for i in sorted(piv, reverse=True):
        for j in piv:
            if j < i and (piv[j] >> i) & 1:
                piv[j] ^= piv[i]
    return piv, n, incons

def run_L(K, L, a, rng, extra_deg3):
    d = len(L) - 1
    A = sqrtpoly(K, deriv(L))
    assert len(A) - 1 == a
    R = resR(K, A, L)
    M = rad_mod(K, R)
    train = []
    for P in irreducibles(K, 2 if extra_deg3 else 3):
        train.append(P)
    if extra_deg3:
        while len(train) < len(irreducibles(K, 2)) + 40:
            P = [rng.randrange(K.q) for _ in range(3)] + [1]
            if omega(K, P) == 1:
                train.append(P)
    rows = []
    for P in train:
        if len(pgcd(K, P, R)) > 1:
            continue
        v = features(K, P, M)
        if v is None:
            continue
        y = 1 if lam(K, compose(K, P, L)) == -1 else 0
        rows.append((v, y))
    piv, n, incons = solve(rows)
    determined = all(i in piv for i in range(1, 1 + K.r))
    free_cols = [i for i in range(n) if i not in piv]
    for i in range(1, 1 + K.r):
        if i in piv and any((piv[i] >> f) & 1 for f in free_cols):
            determined = False
    fitted = [(piv[i] >> n) & 1 if i in piv else None for i in range(1, 1 + K.r)]
    l = L[2 * a + 1]
    b1 = K.sq[K.inv[l]]
    predicted = [K.tr(K.mul[b1][1 << i]) for i in range(K.r)]
    ok = determined and incons == 0 and fitted == predicted
    print(f"q={K.q} d={d} a={a} L={L} R={R} degM={len(M)-1} rows={len(rows)} incons={incons} determined={determined} fitted={fitted} predicted={predicted} {'OK' if ok else 'FAIL'}", flush=True)
    return ok

def make_L(K, rng, d, a):
    while True:
        L = [rng.randrange(K.q) for _ in range(d)] + [1]
        for j in range(2 * a + 3, d, 2):
            L[j] = 0
        if L[2 * a + 1] == 0:
            continue
        return L

rng = random.Random(2026121713)
res = []
K4 = Field(2)
for _ in range(12):
    res.append(run_L(K4, make_L(K4, rng, 6, 1), 1, rng, False))
for _ in range(6):
    res.append(run_L(K4, make_L(K4, rng, 10, 2), 2, rng, False))
K8 = Field(3)
for _ in range(8):
    res.append(run_L(K8, make_L(K8, rng, 6, 1), 1, rng, True))
print(f"LAW D1: {sum(res)}/{len(res)} L pass")
