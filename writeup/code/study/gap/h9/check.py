# Independent check (sympy only): closed form F_L(c) = q^(L-k)(ND_L - ND_{L-1}) against brute-force F_L from a direct
# Berlekamp-Massey (own implementation) on a few random classes; q = 3, n = 8, m = 6 and q = 2, n = 9, m = 7.
import itertools, random, cmath
from sympy import Poly, symbols, rem
x = symbols('x')
def bm(seq, q):
    C = [1]; B = [1]; L = 0; mm = 1; b = 1
    for i, si in enumerate(seq):
        d = (si + sum(C[t]*seq[i-t] for t in range(1, L+1) if t < len(C))) % q
        if d == 0: mm += 1; continue
        T = C[:]; coef = d * pow(b, q-2, q) % q
        C = C + [0]*max(0, len(B)+mm-len(C))
        for t in range(len(B)): C[t+mm] = (C[t+mm] - coef*B[t]) % q
        if 2*L <= i: L = i+1-L; B = T; b = d; mm = 1
        else: mm += 1
    nxt = (-sum(C[t]*seq[len(seq)-t] for t in range(1, L+1) if t < len(C))) % q
    return L, nxt
def monic(q, d):
    for low in itertools.product(range(q), repeat=d): yield Poly([1]+list(reversed(low)), x, modulus=q)
def nd(G, q, j, k):
    return sum(1 for C in monic(q, j) if (rem(G, C).degree() < k))
random.seed(7); bad = 0; tot = 0
for (q, n, m) in [(3, 8, 6), (2, 9, 7)]:
    k = n - m
    for _ in range(4):
        c = [random.randrange(q) for _ in range(m)]  # c_{n-1} .. c_{n-m}
        G = Poly([1] + c + [0]*k, x, modulus=q)
        for L in range(k+1, n//2 + 1):
            F = 0
            for lam in itertools.product(range(q), repeat=m):
                seq = [0]*k + list(reversed(lam))  # s_k..s_{n-1} = lam_{n-m}..lam_{n-1}
                Lc, nx = bm(seq, q)
                if Lc != L: continue
                dot = sum(a*b for a, b in zip(lam, c))
                F += cmath.exp(-2j*cmath.pi*((dot + nx) % q)/q)
            pred = q**(L-k) * (nd(G, q, L, k) - nd(G, q, L-1, k))
            tot += 1
            if abs(F - pred) > 1e-6: bad += 1; print("MISMATCH", q, n, m, c, L, F, pred)
print("check: cases", tot, "mismatches", bad)
