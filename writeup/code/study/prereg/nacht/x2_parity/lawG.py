import random
from gf import Field, trim, padd, pmul, pmod, pdivmod, pgcd, monic, deriv, omega, lam, compose, rand_monic
from c5 import sqrtpoly, resR, inv_mod, irreducibles

K = Field(2)
IRR = irreducibles(K, 4)
IRR3 = [P for P in IRR if len(P) - 1 <= 3]

def hasse(L, j):
    return trim([L[i] if (i & j) == j else 0 for i in range(j, len(L))])

def factor(f):
    out = []
    f = monic(K, f)
    for P in IRR3:
        m = 0
        while len(f) > 1:
            q, r = pdivmod(K, f, P)
            if r:
                break
            f = q
            m += 1
        if m:
            out.append((P, m))
    assert len(f) == 1
    return out

def ppow(P, e):
    r = [1]
    for _ in range(e):
        r = pmul(K, r, P)
    return r

def features(F, N, use_s):
    k = len(F) - 1
    v = [k & 1]
    if use_s:
        v += [(F[k - 1] >> i) & 1 for i in range(K.r)]
    if len(N) > 1:
        iv = inv_mod(K, F, N)
        g = pmod(K, pmul(K, deriv(F), iv), N)
        for i in range(len(N) - 1):
            c = g[i] if i < len(g) else 0
            v += [(c >> b) & 1 for b in range(K.r)]
    return v

def works(train, tests, N, use_s):
    piv = {}
    n = None
    for F, y in train:
        v = features(F, N, use_s)
        n = len(v)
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
                return False
    for F, y in tests:
        v = features(F, N, use_s)
        x = sum(b << i for i, b in enumerate(v))
        acc = 0
        for i in range(n):
            if (x >> i) & 1:
                if i not in piv:
                    return False
                x ^= piv[i] & ((1 << n) - 1)
                acc ^= (piv[i] >> n) & 1
        if acc != y:
            return False
    return True

rng = random.Random(2026121741)
bad = {"G1": 0, "G2": 0, "G3": 0, "G4": 0}
appl = {"G1": 0, "G2": 0, "G3": 0, "G4": 0}
nL = 0
while nL < 30:
    d = rng.randint(5, 9)
    L = [rng.randrange(4) for _ in range(d)] + [1]
    dL = deriv(L)
    if not dL:
        continue
    A = sqrtpoly(K, dL)
    a = len(A) - 1
    if a > 3:
        continue
    nL += 1
    R = resR(K, A, L)
    rf = factor(R) if a > 0 else []
    pis = [P for P, m in rf]
    v = {tuple(P): m for P, m in rf}
    rhos = factor(A) if a > 0 else []
    info = []
    for rho, m in rhos:
        e = next(j for j in range(1, d + 1) if pmod(K, hasse(L, j), rho))
        Rr = resR(K, rho, L)
        pi = [P for P in pis if not pmod(K, Rr, P)]
        assert len(pi) == 1
        info.append((rho, m, e, tuple(pi[0])))
    wild = {tuple(P): any(pi == tuple(P) and e % 2 == 0 for rho, m, e, pi in info) for P in pis}
    single_e2 = {}
    for P in pis:
        dp = len(P) - 1
        wp = sum((len(rho) - 1) // dp for rho, m, e, pi in info if pi == tuple(P) and e % 2 == 0)
        e2 = any(e == 2 for rho, m, e, pi in info if pi == tuple(P))
        single_e2[tuple(P)] = (wp == 1 and e2)
    M = [1]
    Mw = [1]
    for P in pis:
        u = ppow(P, 2 * v[tuple(P)] - 1)
        M = pmul(K, M, u)
        if wild[tuple(P)]:
            Mw = pmul(K, Mw, u)
    train = []
    for P in IRR:
        if pgcd(K, P, R) != [1]:
            continue
        train.append((P, 1 if lam(K, compose(K, P, L)) * (lam(K, P) ** d) == -1 else 0))
    tests = []
    while len(tests) < 40:
        F = rand_monic(K, rng, 5)
        if len(tests) < 30 and omega(K, F) != 1:
            continue
        if pgcd(K, F, R) != [1]:
            continue
        tests.append((F, 1 if lam(K, compose(K, F, L)) * (lam(K, F) ** d) == -1 else 0))
    full_ok = works(train, tests, M, True)
    hyp = (d % 2 == 1) or (4 * a + 2 > d)
    g1 = works(train, tests, M, False) if hyp else None
    g2 = works(train, tests, Mw, True) and (works(train, tests, Mw, False) if hyp else True)
    js = {}
    for P in pis:
        jmin = None
        for j in range(0, 2 * v[tuple(P)]):
            N = [1]
            for Q in pis:
                N = pmul(K, N, ppow(Q, j if Q == P else 2 * v[tuple(Q)] - 1))
            if works(train, tests, N, True):
                jmin = j
                break
        js[tuple(P)] = jmin
    if hyp:
        appl["G1"] += 1
        bad["G1"] += not g1
    appl["G2"] += 1
    bad["G2"] += not g2
    for P in pis:
        j = js[tuple(P)]
        appl["G3"] += 1
        bad["G3"] += (j is None) or (j >= 2 and j % 2 == 0)
        alltame = not wild[tuple(P)]
        if alltame or single_e2[tuple(P)]:
            appl["G4"] += 1
            bad["G4"] += (alltame and j != 0) or (single_e2[tuple(P)] and (j is None or j < 1))
    print(f"L={L} d={d} a={a} R={R} pis={[(list(P), v[tuple(P)], js[tuple(P)], wild[tuple(P)], single_e2[tuple(P)]) for P in pis]} crit={[(r, m, e) for r, m, e, p in info]} full_ok={full_ok} G1={g1} G2={g2} ntrain={len(train)}", flush=True)
for c in ("G1", "G2", "G3", "G4"):
    print(f"{c}: exceptions {bad[c]} of {appl[c]} applicable cases")
