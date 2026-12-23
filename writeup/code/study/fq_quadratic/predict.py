"""Leading-order prediction of V'(q; n, d) for n+2 <= d <= 2n+1 from identity (1) and the functional equation,
under 'perfect equidistribution' of the irreducibles of degree n in the residue classes modulo polynomials h of
degree i <= 2n+1-d (i.e. T_h = sum_f (f/h) = 0 for non-square h, = I for square h).
L(u, chi_{ff'}) = (1 - u) L*(u), L* of degree 2n-2 with c*_{2n-2-j} = q^{n-1-j} c*_j, c*_j = sum_{i<=j} c_i,
c_i = sum_{deg h = i} chi(h);  mean over pairs f != f':  <c_i> = #squares(i) - (q^i - #squares(i))/(I - 1),
#squares(i) = q^{i/2} for even i, else 0 (the T_h^2 - I identity: sum_{f != f'} chi_{ff'}(h) = T_h^2 - I_n(h)).
off(n, d) = I (I - 1) * sum_k (k+1) [<c_{d-2nk}> - q <c_{d-2nk-2}>],  V' = 1 + off / D,  D ~ I q^d (1 - 1/q) (1 - 1/q^n)^... (coprimality: take D = I * #g * (1 - 1/q^n)).
Exact/MC values to compare are typed in from q3_table.log, mc_q3_n*.log, exact_n4.log.
"""
import math, sys
q = 3
def I_n(n):
    # Gauss formula
    from sympy import mobius, divisors
    return sum(mobius(n // k) * q**k for k in divisors(n)) // n

def mean_c(i, I):
    if i < 0: return 0.0
    if i == 0: return 1.0
    sq = q ** (i // 2) if i % 2 == 0 else 0
    return sq - (q**i - sq) / (I - 1)

def mean_cstar(j, I):
    return sum(mean_c(i, I) for i in range(0, j + 1))

def mean_coeff(j, n, I):
    """mean of c_j = [u^j] (1-u) L*(u) = c*_j - c*_{j-1}, with c*_j for j > n-1 by the functional equation."""
    def cs(j):
        if j < 0: return 0.0
        if j > 2 * n - 2: return 0.0
        if j <= n - 1: return mean_cstar(j, I)
        return q ** (j - (n - 1)) * mean_cstar(2 * n - 2 - j, I)
    if j < 0 or j > 2 * n - 1: return 0.0
    return cs(j) - cs(j - 1)

def predict(n, d):
    I = I_n(n)
    off = 0.0; k = 0
    while d - 2 * n * k >= 0:
        off += (k + 1) * (mean_coeff(d - 2 * n * k, n, I) - q * mean_coeff(d - 2 * n * k - 2, n, I)); k += 1
    off *= I * (I - 1)
    ng = q**d - q**(d - 1)
    D = I * ng * (1 - 1 / q**n)
    return 1 + off / D

obs = {(3,5): 19/27, (3,6): 55/81, (3,7): 265/243, (4,6): 205/243, (4,7): 7/9, (4,8): 1687/2187, (4,9): 1.10587,
       (5,7): 22/27, (5,8): 22/27, (5,9): 0.8244, (5,10): 0.7859, (5,11): 1.0838,
       (6,8): 0.8572, (6,9): 0.8588, (6,12): 0.8214, (7,9): 0.8967, (7,11): 0.8404, (7,14): 0.8548}
print('%3s %3s %8s %9s %9s %8s' % ('n', 'd', 'pred V\'', 'observed', 'obs V\'', '1-1/n'))
for (n, d), v in sorted(obs.items()):
    I = I_n(n); cop = 1 - 1 / q**n  # exact V -> V' approx: V' = V / coprimality fraction (fraction of g coprime to f ~ 1 - 1/q^n)
    vp = v / cop if (n, d) not in [(4, 9)] else v
    print('%3d %3d %8.4f %9.4f %9.4f %8.4f' % (n, d, predict(n, d), v, vp, 1 - 1 / n))
