import random
from fp import Fp, trim

def run(p, seed):
    K = Fp(p)
    rng = random.Random(seed)
    tot = mis1 = mis2 = discbad = 0
    nL = 0
    while nL < 30:
        d = rng.randint(3, 9)
        L = [rng.randrange(p) for _ in range(d)] + [1]
        dL = K.deriv(L)
        if not dL:
            continue
        nL += 1
        e = len(dL) - 1
        lcp = dL[-1]
        Lm = K.monic(dL)
        chi = K.charpoly(K.mult_matrix(K.mod(L, Lm), Lm)) if e > 0 else [1]
        sgn = -1 if (d * (d - 1) // 2 + d * e + e) % 2 else 1
        D = K.scal(sgn * pow(lcp, d, p), chi)
        for c in range(p):
            f = K.sub(L, [c])
            direct = (-1 if (d * (d - 1) // 2) % 2 else 1) * K.res_monic(f, K.deriv(f))
            val = 0
            for a in reversed(D):
                val = (val * c + a) % p
            if (direct - val) % p:
                discbad += 1
        eps = K.eta((-1 if (d * (d - 1) // 2 + d * e) % 2 else 1) * pow(lcp, d, p))
        nf = 0
        while nf < 20:
            k = rng.randint(1, 6)
            F = [rng.randrange(p) for _ in range(k)] + [1]
            if len(K.gcd(F, chi)) > 1:
                continue
            nf += 1
            tot += 1
            lF = K.lam(F)
            actual = K.lam(K.compose(F, L))
            pred1 = (lF ** d) * (eps ** k) * K.eta(K.res_monic(chi, F))
            pred2 = (lF ** d) * K.eta(K.res_monic(F, D))
            mis1 += pred1 != actual
            mis2 += pred2 != actual
        print(f"q={p} L={L} d={d} e={e} D={D} eps={eps}")
    print(f"q={p}: cases={tot} E1(Jacobi form) mismatches={mis1} Stickelberger-direct mismatches={mis2} disc-sanity failures={discbad}")

def cayley_check(p, seed):
    K = Fp(p)
    rng = random.Random(seed)
    bad = 0
    for _ in range(50):
        n = rng.randint(1, 8)
        M = [[rng.randrange(p) for _ in range(n)] for _ in range(n)]
        cp = K.charpoly(M)
        R = [[0] * n for _ in range(n)]
        Pw = [[int(i == j) for j in range(n)] for i in range(n)]
        for c in cp:
            R = [[(R[i][j] + c * Pw[i][j]) % p for j in range(n)] for i in range(n)]
            Pw = [[sum(Pw[i][l] * M[l][j] for l in range(n)) % p for j in range(n)] for i in range(n)]
        if any(any(row) for row in R) or len(cp) != n + 1 or cp[-1] != 1:
            bad += 1
    return bad

print("charpoly Cayley-Hamilton failures q=3:", cayley_check(3, 1), "q=5:", cayley_check(5, 2))
run(3, 2026121714)
run(5, 2026121714)
