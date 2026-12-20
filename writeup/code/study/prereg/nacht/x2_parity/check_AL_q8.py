import random
from gf import Field, lam, compose, rand_monic
K = Field(3)
rng = random.Random(2026121721)
bad = tot = 0
for kind in ("x8+ax+b", "F2-linearized deg 8"):
    for _ in range(10):
        a = [rng.randrange(1, 8)] + [0] * 3
        if kind == "F2-linearized deg 8":
            a = [rng.randrange(1, 8), rng.randrange(8), rng.randrange(8), rng.randrange(1, 8)]
        else:
            a[3] = 1
        L = [rng.randrange(8)] + [0] * 8
        for i in range(4):
            L[1 << i] ^= a[i]
        for _ in range(12):
            k = rng.randint(1, 4)
            F = rand_monic(K, rng, k)
            tot += 1
            if lam(K, compose(K, F, L)) != 1:
                bad += 1
        print(kind, "L =", L, "running bad =", bad, flush=True)
print(f"AL_q8 degree 8: {tot} cases, lambda = -1 in {bad}")
neg = 0
for _ in range(10):
    L = [rng.randrange(8), rng.randrange(1, 8), 0, 0, 1]
    for _ in range(10):
        F = rand_monic(K, rng, rng.randint(1, 4))
        neg += lam(K, compose(K, F, L)) == -1
print(f"control degree 4 (x^4 + a x + b): lambda = -1 in {neg}/100")
gl = glbad = 0
for _ in range(6):
    while True:
        L = [rng.randrange(8) for _ in range(6)] + [1]
        L[3] = L[5] = 0
        if L[1]:
            break
    lamL = lam(K, L)
    for _ in range(15):
        k = rng.randint(1, 4)
        F = rand_monic(K, rng, k)
        s = F[k - 1]
        Ls = L[:]
        Ls[0] ^= s
        pred = lamL ** (k + 1) * lam(K, Ls)
        gl += 1
        glbad += pred != lam(K, compose(K, F, L))
print(f"GL_8 (d = 6, L' constant): {gl} cases, mismatches {glbad}")
