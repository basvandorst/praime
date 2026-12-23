"""Structure of W_4 (sum over ALL monic quartics h of T_h^2 - I_n(h)) for prime n >= 3.
Squarefree quartic h: chi_h even, L(u, chi_h) = (1 - u)(1 - a u + q u^2), a = trace of the genus-1 curve y^2 = h
(a = -(-1)^((q-1)/2) [sum_t chi2(h(t)) + chi2(1)] ... determined below from c_1 = sum_{deg f = 1} chi_h(f):
 c_1 = -1 - a, so a = -1 - c_1).  Then n T_h = -(a_n - a_1) for prime n (A(m) = -(1 + a_m)).
Non-squarefree quartics: T_h = T_rad(h) (n >= 3 so no f divides h); their contribution is known from W_1, W_2 data.
Check: W_4 = sum_{sqfree} [(a_n - a_1)^2/n^2 - I] + sum_{non-sqfree} [T_rad^2 - I].
Also print the moments of a over squarefree quartics (Birch for the even-character family).
"""
import sys
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, pgcd, deriv, deg

def a_m(a, m, q):
    x0, x1 = 2, a
    for _ in range(m - 1): x0, x1 = x1, a * x1 - q * x0
    return x1

def main(q, n):
    irr = irreducibles(n, q); I = len(irr); lin = list(monics(1, q))
    W4 = 0; pred = 0; M = {k: 0 for k in (2, 4, 6, 8, 10)}; nsq = 0; bad = 0
    for h in monics(4, q):
        T = sum(jacobi(f, h, q) for f in irr); W4 += T * T - I
        if deg(pgcd(h, deriv(h, q), q)) == 0:
            nsq += 1
            c1 = sum(jacobi(l, h, q) for l in lin); a = -1 - c1
            if n * T != -(a_m(a, n, q) - a): bad += 1
            pred += (a_m(a, n, q) - a) ** 2 // (n * n) - I
            for k in M: M[k] += a ** k
        else:
            pred += T * T - I
    print('q=%d n=%d I=%d  W4=%d  predicted=%d  %s  sqfree quartics %d  trace-formula mismatches %d  moments of a: %s'
          % (q, n, I, W4, pred, 'PASS' if W4 == pred else 'FAIL', nsq, bad, M), flush=True)

if __name__ == '__main__':
    for q, n in [(3,3),(3,5),(3,7),(5,3),(5,5),(7,3)]:
        main(q, n)
