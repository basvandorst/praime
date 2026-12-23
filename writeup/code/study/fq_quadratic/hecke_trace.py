"""Tr(T_p | S_k(SL_2(Z))) for even k <= 30 and small primes p, from q-expansions.
Basis of S_k: Delta^j E_4^a E_6^b with 12 j + 4a + 6b = k, j >= 1 (a, b >= 0), restricted to a spanning set of dim S_k forms.
T_p f = sum_m [a_{pm}(f) + p^(k-1) a_{m/p}(f)] q^m.  The matrix of T_p in the basis is read off from the first dim coefficients.
Prints a table and checks k = 12, 16, 18 against Delta, Delta E4, Delta E6 eigenvalues.
"""
from sympy import divisor_sigma, Matrix, Rational
import sys

def series_mul(f, g, N):
    out = [0] * N
    for i, fi in enumerate(f):
        if fi:
            for j in range(N - i): out[i + j] += fi * g[j]
    return out

def basics(N):
    poly = [0] * N; poly[0] = 1
    for k in range(1, N):
        for _ in range(24):
            for i in range(N - 1, k - 1, -1): poly[i] -= poly[i - k]
    D = [0] + poly[:N - 1]
    E4 = [1] + [240 * int(divisor_sigma(m, 3)) for m in range(1, N)]
    E6 = [1] + [-504 * int(divisor_sigma(m, 5)) for m in range(1, N)]
    return D, E4, E6

def dim_S(k):
    if k % 2 or k < 12: return 0
    return k // 12 - 1 if k % 12 == 2 else k // 12

def basis(k, N, D, E4, E6):
    d = dim_S(k); forms = []
    for j in range(1, d + 1):
        r = k - 12 * j
        # choose a, b with 4a + 6b = r
        for b in range(0, r // 6 + 1):
            if (r - 6 * b) % 4 == 0:
                a = (r - 6 * b) // 4; break
        else: continue
        f = [1] + [0] * (N - 1)
        for _ in range(j): f = series_mul(f, D, N)
        for _ in range(a): f = series_mul(f, E4, N)
        for _ in range(b): f = series_mul(f, E6, N)
        forms.append(f)
    assert len(forms) == d
    return forms

def trace(k, p, N, D, E4, E6):
    d = dim_S(k)
    if d == 0: return 0
    B = basis(k, N, D, E4, E6)
    M = Matrix([[Rational(f[m]) for m in range(1, d + 1)] for f in B])   # rows: basis forms, cols: coefficients q^1..q^d
    Tp = []
    for f in B:
        g = [0] * (d + 1)
        for m in range(1, d + 1):
            g[m] = f[p * m] + (p ** (k - 1) * f[m // p] if m % p == 0 else 0)
        Tp.append([Rational(g[m]) for m in range(1, d + 1)])
    Tp = Matrix(Tp)
    X = (M.T).solve(Tp.T).T   # Tp = X M
    return X.trace()

if __name__ == '__main__':
    N = 40
    D, E4, E6 = basics(N)
    ps = [3, 5, 7]
    print('k   dim  ' + '  '.join('Tr T_%d' % p for p in ps))
    for k in range(12, 31, 2):
        print('%2d  %d   ' % (k, dim_S(k)) + '  '.join(str(trace(k, p, N, D, E4, E6)) for p in ps))
    print('check: tau(3,5,7) = 252, 4830, -16744; a16(3) = -3348; a18(3) = ?')
