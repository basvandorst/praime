"""Test the read-off rule for b >= 1:  T_{a,b} = poly + (L^{b+1} - L) * Endo_motive(a-b+2) + (1 - L) * S[Gamma_0(2), a+b-2]_full,
where Endo_motive(k') = tau_{1,k} S[G0(2),k']new + tau^-_k S^+[k']new + tau^+_k S^-[k']new + (2 tau_{1,k} + tau_{2,k}) S[1,k'],  k = a+b+4
(i.e. the endoscopy enters with -L instead of -L^{b+1}).  Checks whether the remainder is a polynomial of degree <= b+3 (exact on all primes)."""
import sys
from sympy import Rational, Matrix
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W
qs = W.qs
def endo_motive(a, b, q):
    k, kp = a + b + 4, a - b + 2
    return W.dnew(k, 1) * W.tnew(kp, 2, q) + W.dsign(k, -1) * W.tsign(kp, 1, q) + W.dsign(k, 1) * W.tsign(kp, -1, q) + (2 * W.dnew(k, 1) + W.dnew(k, 2)) * W.tnew(kp, 1, q)
def is_poly(y, deg):
    cols = list(range(deg + 1))
    A = Matrix([[Rational(q) ** j for j in cols] for q in qs[:len(cols)]]); bv = Matrix([y[q] for q in qs[:len(cols)]])
    sol = A.LUsolve(bv)
    ok = all(sum(sol[j] * Rational(q) ** j for j in cols) == y[q] for q in qs[len(cols):])
    return ok, [str(c) for c in sol]
if __name__ == '__main__':
  for key in sys.argv[1:]:
    a, b = map(int, key.split(',')); m = W.branching(a, b)
    y = {}
    for q in qs:
        T = Rational(int(W.Es[key][str(q)]), q * (q - 1)) + W.product_locus(a, b, q, m) - W.eis(a, b, q) - W.endo(a, b, q) - W.lifts(a, b, q)
        y[q] = T - (q**(b + 1) - q) * endo_motive(a, b, q) - (1 - q) * W.SG02_full(a + b - 2, q)
    ok, co = is_poly(y, b + 3)
    print('(%d,%d): remainder polynomial? %s  coefficients q^0.. = %s' % (a, b, ok, co if ok else '-'), flush=True)
