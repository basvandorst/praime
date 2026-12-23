"""Ansatz from the Eichler-Selberg shape: q A_m/# = (q - 1) - lambda Tr(T_q|S_{m+2}) + mu q Tr(T_q|S_m), even m, 4 <= m <= 20.
Fit lambda, mu on primes 3..23, hold out 29, 31 (S_14 = 0; S_12, S_16, S_18, S_20, S_22 one-dimensional)."""
import sys; sys.path.insert(0, '.')
from am_sums import family, forms
from sympy import Matrix, Rational, primerange
ps = list(primerange(3, 32)); F = forms(32); F[14] = [0] * 32; F[4] = F[6] = F[8] = F[10] = [0] * 32
data = {q: family(q, 20) for q in ps}
for m in range(4, 21, 2):
    rows, rhs = [], []
    for q in ps[:-2]:
        rows.append([Rational(F[m + 2][q]), Rational(q * F[m][q])]); rhs.append(Rational(q * data[q][m], q * q * (q - 1)) - (q - 1))
    A = Matrix(rows); b = Matrix(rhs)
    cols = [i for i in range(2) if any(A[r, i] != 0 for r in range(A.rows))]
    if not cols:
        print('A_%2d: both traces vanish; residual of (q-1):' % m, [str(x) for x in rhs]); continue
    A2 = A[:, cols]; sol = A2.solve_least_squares(b)
    resid = max(abs(x) for x in (A2 * sol - b))
    tests = [str(sum(sol[i] * [Rational(F[m + 2][q]), Rational(q * F[m][q])][c] for i, c in enumerate(cols)) - (Rational(q * data[q][m], q * q * (q - 1)) - (q - 1))) for q in ps[-2:]]
    print('A_%2d: coefficients %s for %s  fit resid %s  held-out %s' % (m, [str(x) for x in sol], [['Tr S_%d' % (m + 2), 'q Tr S_%d' % m][c] for c in cols], resid, tests), flush=True)
