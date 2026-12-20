import random, math
from fp import Fp, trim
p = 3
K = Fp(p)
rng = random.Random(2026121752)

def irreducibles(m):
    out = []
    for c in range(p ** m):
        f = []
        x = c
        for _ in range(m):
            f.append(x % p)
            x //= p
        f.append(1)
        if K.gcd(f, K.deriv(f)) == [1] and K.nullity(f) == 1:
            out.append(f)
    return out

PS = {m: irreducibles(m) for m in (7, 8)}
pool = {}
cells = cells_ok = exc = 0
for d in (4, 5):
    n = 0
    while n < 20:
        L = [rng.randrange(p) for _ in range(d)] + [1]
        dL = K.deriv(L)
        if not dL:
            continue
        cyc = any(K.sub(L, K.compose([e] + [0] * d, [c, 1]) if False else []) == [] for c in range(p) for e in range(p))
        is_power = False
        for c in range(p):
            base = [1]
            for _ in range(d):
                base = K.mul(base, [c, 1])
            diff = K.sub(L, base)
            if len(diff) <= 1:
                is_power = True
        if is_power:
            continue
        e = len(dL) - 1
        lcp = dL[-1]
        Lm = K.monic(dL)
        chi = K.charpoly(K.mult_matrix(K.mod(L, Lm), Lm)) if e > 0 else [1]
        if len(chi) <= 1:
            continue
        n += 1
        eps = K.eta((-1 if (d * (d - 1) // 2 + d * e) % 2 else 1) * pow(lcp, d, p))
        line = f"L={L} d={d} e={e} chi={chi} eps={eps}"
        for m in (7, 8):
            npred = nirr = 0
            for P in PS[m]:
                if len(K.gcd(P, chi)) > 1:
                    continue
                pred = ((-1) ** d) * (eps ** m) * K.eta(K.res_monic(chi, P))
                G = K.compose(P, L)
                nul = K.nullity(G)
                actual = -1 if nul % 2 else 1
                if pred != actual:
                    exc += 1
                if nul == 1 and pred != -1:
                    exc += 1
                if pred == -1:
                    npred += 1
                    nirr += nul == 1
            c = d * nirr / npred if npred else 0
            pp = 2 / d
            se = d * math.sqrt(npred * pp * (1 - pp)) / npred if npred else 0
            if npred >= 100:
                cells += 1
                ok = abs(c - 2) <= 3.5 * se + 0.10
                cells_ok += ok
                a, b = pool.get((d, m), (0, 0))
                pool[(d, m)] = (a + npred, b + nirr)
            line += f" | m={m} Npred={npred} Nirr={nirr} c={c:.3f} se={se:.3f}"
        print(line, flush=True)
print(f"H2a exceptions = {exc}")
for (d, m), (np_, ni) in sorted(pool.items()):
    pp = 2 / d
    cp = d * ni / np_
    se = d * math.sqrt(np_ * pp * (1 - pp)) / np_
    print(f"H2b d={d} m={m} sumNpred={np_} sumNirr={ni} c_pool={cp:.4f} SE={se:.4f} tol={3*se+0.05:.4f} {'PASS' if abs(cp-2) <= 3*se+0.05 else 'FAIL'}")
print(f"H2c cells ok {cells_ok}/{cells} = {cells_ok/cells:.3f}")
