"""Even moments M_{2k}(q) = sum over monic squarefree cubics h in F_q[t] of a_1(h)^{2k}, where
1 - a_1 u + q u^2 = L(u, chi_h) (a_1 = (-1)^((q+1)/2) sum_t chi2(h(t))).
Fit: q M_{2k}/#  (# = q^2 (q-1)) = polynomial in q of degree k+1 (Sato-Tate leading Catalan term) - lambda_k tau(q) [+ ...].
Exact rationals; the fit uses the primes 3..23 and is checked on 29, 31.
"""
import sys
from fractions import Fraction
from sympy import Matrix, Rational, primerange

def chi2tab(q): return [0] + [1 if pow(c, (q - 1) // 2, q) == 1 else -1 for c in range(1, q)]

def moments(q, K):
    ch = chi2tab(q); M = [0] * (K + 1); cnt = 0
    # h = t^3 + b t^2 + c t + d; squarefree iff disc != 0: disc of cubic x^3+bx^2+cx+d = b^2c^2 - 4c^3 - 4b^3d - 27d^2 + 18bcd
    for b in range(q):
        for c in range(q):
            for d in range(q):
                disc = (b*b*c*c - 4*c**3 - 4*b**3*d - 27*d*d + 18*b*c*d) % q
                if disc == 0: continue
                cnt += 1
                S = sum(ch[(t**3 + b*t*t + c*t + d) % q] for t in range(q))
                a = -S if q % 4 == 1 else S
                for k in range(K + 1): M[k] += a ** (2 * k)
    assert cnt == q * q * (q - 1)
    return M, cnt

def tau(n):
    # Ramanujan tau by the q-expansion of Delta = q prod (1-q^k)^24, up to n
    N = n + 1; coef = [0] * N; coef[1] = 1
    # multiply by prod_{k>=1} (1 - x^k)^24
    poly = [0] * N; poly[0] = 1
    for k in range(1, N):
        for _ in range(24):
            for i in range(N - 1, k - 1, -1): poly[i] -= poly[i - k]
    # Delta = x * poly
    return poly[n - 1]

if __name__ == '__main__':
    K = 6
    data = {}
    for q in primerange(3, 32):
        M, cnt = moments(q, K); data[q] = (M, cnt)
        print('q=%2d #=%d  q M/# =' % (q, cnt), [str(Fraction(q * M[k], cnt)) for k in range(1, K + 1)], flush=True)
    fitq = [3, 5, 7, 11, 13, 17, 19, 23]
    for k in range(1, K + 1):
        # unknowns: polynomial coefficients c_0..c_{k+1} and lambda (coefficient of tau(q)); use lambda only for 2k+2 >= 12
        use_tau = (2 * k + 2 == 12)
        rows = []; rhs = []
        for q in fitq:
            M, cnt = data[q]
            rows.append([Rational(q) ** j for j in range(k + 2)] + ([Rational(tau(q))] if use_tau else [])); rhs.append(Rational(q * M[k], cnt))
        A = Matrix(rows); bvec = Matrix(rhs)
        sol = A.solve_least_squares(bvec) if A.rows > A.cols else A.solve(bvec)
        resid = max(abs(x) for x in (A * sol - bvec))
        tests = []
        for q in [29, 31]:
            M, cnt = data[q]
            pred = sum(sol[j] * Rational(q) ** j for j in range(k + 2)) + (sol[k + 2] * tau(q) if use_tau else 0)
            tests.append(str(pred - Rational(q * M[k], cnt)))
        print('M_%d: q M/# = poly coefficients (low first) %s%s  fit residual %s  test residual q=29,31: %s' %
              (2 * k, [str(x) for x in sol[:k + 2]], ('  tau coefficient %s' % sol[k + 2]) if use_tau else '', resid, tests), flush=True)
