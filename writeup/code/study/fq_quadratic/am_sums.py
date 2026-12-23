"""Family sums A_m(q) = sum over squarefree monic cubics h of a_m(h), a_m = alpha^m + conj(alpha)^m (Frobenius of y^2 = eps h).
Claim (Birch / Eichler-Selberg shape): q A_m / (q^2 (q-1)) = polynomial in q  -  Tr(T_q | S_{m+2}) for even m.
Fit on primes 3..23, hold out 29, 31; S_12, S_16, S_18 one-dimensional (Delta, Delta E4, Delta E6), S_14 = 0, S_20 = Delta E8 (E8 = E4^2), S_22 = Delta E10 (E10 = E4 E6).
"""
from sympy import Matrix, Rational, primerange, divisor_sigma

def chi2tab(q): return [0] + [1 if pow(c, (q - 1) // 2, q) == 1 else -1 for c in range(1, q)]

def family(q, mmax):
    ch = chi2tab(q); A = [0] * (mmax + 1)
    for b in range(q):
        for c in range(q):
            for d in range(q):
                if (b*b*c*c - 4*c**3 - 4*b**3*d - 27*d*d + 18*b*c*d) % q == 0: continue
                S = sum(ch[(t**3 + b*t*t + c*t + d) % q] for t in range(q))
                a = -S if q % 4 == 1 else S
                x0, x1 = 2, a; A[0] += 2; A[1] += a
                for m in range(2, mmax + 1):
                    x0, x1 = x1, a * x1 - q * x0; A[m] += x1
    return A

def series_mul(f, g, N):
    out = [0] * N
    for i, fi in enumerate(f):
        if fi:
            for j in range(N - i): out[i + j] += fi * g[j]
    return out

def forms(N):
    poly = [0] * N; poly[0] = 1
    for k in range(1, N):
        for _ in range(24):
            for i in range(N - 1, k - 1, -1): poly[i] -= poly[i - k]
    D = [0] + poly[:N - 1]
    E4 = [1] + [240 * int(divisor_sigma(m, 3)) for m in range(1, N)]
    E6 = [1] + [-504 * int(divisor_sigma(m, 5)) for m in range(1, N)]
    return {12: D, 16: series_mul(D, E4, N), 18: series_mul(D, E6, N), 20: series_mul(series_mul(D, E4, N), E4, N), 22: series_mul(series_mul(D, E4, N), E6, N)}

if __name__ == '__main__':
    ps = list(primerange(3, 32)); N = 32; F = forms(N); MMAX = 20
    data = {q: family(q, MMAX) for q in ps}
    fitq, testq = ps[:-2], ps[-2:]
    for m in range(2, MMAX + 1, 2):
        k = m + 2; has = k in F
        rows, rhs = [], []
        for q in fitq:
            rows.append([Rational(q) ** j for j in range(m // 2 + 2)] + ([Rational(F[k][q])] if has else [])); rhs.append(Rational(q * data[q][m], q * q * (q - 1)))
        A = Matrix(rows); b = Matrix(rhs)
        sol = A.solve_least_squares(b)
        resid = max(abs(x) for x in (A * sol - b))
        tests = [str(sum(sol[j] * Rational(q) ** j for j in range(m // 2 + 2)) + (sol[-1] * F[k][q] if has else 0) - Rational(q * data[q][m], q * q * (q - 1))) for q in testq]
        print('A_%2d: q A_m/# = poly %s %s fit resid %s held-out %s' % (m, [str(x) for x in sol[:m // 2 + 2]], ('coefficient of S_%d eigenvalue: %s' % (k, sol[-1])) if has else '(S_%d = 0)' % k, resid, tests), flush=True)
