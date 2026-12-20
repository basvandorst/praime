"""Gedeelde hulpfuncties ronde 14 (zuivere Python)."""
import math, random
from fractions import Fraction as Fr

RIJEN = [(225, 4), (441, 5), (1521, 8), (4225, 9), (8281, 10), (13225, 14), (43681, 15)]

def zeef(N):
    s = bytearray([1]) * (N + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(N) + 1):
        if s[i]: s[i*i::i] = bytearray(len(range(i*i, N+1, i)))
    return s

def priemen(N):
    s = zeef(N); return [i for i in range(N + 1) if s[i]]

def is_sq(x): return x >= 0 and math.isqrt(x) ** 2 == x

def ontbind_semipriem(m):
    for p in range(2, math.isqrt(m) + 1):
        if m % p == 0: return p, m // p
    return None

def controle(maxpq=50):
    """Alle (pq)^2 met 2 < p < q priem < maxpq: lijst van (n, p, q, f, b)."""
    P = [p for p in priemen(maxpq) if p > 2]
    out = []
    for i, p in enumerate(P):
        for q in P[i+1:]:
            out.append((p*p*q*q, p, q, (p+q)//2, (q-p)//2))
    return out

def rijen_pqfb():
    out = []
    for n, f in RIJEN:
        m = math.isqrt(n); p, q = ontbind_semipriem(m)
        assert (p+q)//2 == f
        out.append((n, p, q, f, (q-p)//2))
    return out

def los_op(A, y):
    """Exacte kleinste-kwadratenoplossing (normaalvergelijkingen) in Fractions; A lijst van rijen."""
    k = len(A[0])
    M = [[Fr(0)]*(k+1) for _ in range(k)]
    for r, yy in zip(A, y):
        for i in range(k):
            if r[i] == 0: continue
            for j in range(k):
                M[i][j] += Fr(r[i]*r[j])
            M[i][k] += Fr(r[i]*yy)
    # Gauss-Jordan
    piv = []
    row = 0
    for col in range(k):
        pr = next((r for r in range(row, k) if M[r][col] != 0), None)
        if pr is None: continue
        M[row], M[pr] = M[pr], M[row]
        inv = 1 / M[row][col]
        M[row] = [v*inv for v in M[row]]
        for r in range(k):
            if r != row and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [a - fac*b for a, b in zip(M[r], M[row])]
        piv.append(col); row += 1
    x = [Fr(0)]*k
    for r, col in enumerate(piv): x[col] = M[r][k]
    return x

def miller_rabin(n, rounds=20):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for _ in range(rounds):
        a = random.randrange(2, n-1); x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
