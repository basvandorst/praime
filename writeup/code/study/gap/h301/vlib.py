"""V(beta,n) for beta = Y/x^2, exactly and fast. Section 346 (h301).

V := Var_c(sum_{h<n} psi(c + h beta)) / Var(psi)
   = n + 12 sum_{d=1}^{n-1} (n-d) B_2({d beta}),   B_2(u) = u^2 - u + 1/6.

beta is rational: {d beta} = (d*Y mod x^2)/x^2, so everything is integer-exact.
"""
import numpy as np
from fractions import Fraction


def residues(Y, x, n):
    """r_d = (d*Y) mod x^2 for d = 0..n-1, exactly, as int64."""
    x2 = x * x
    b = Y % x2
    # guard the one real overflow risk: (n-1)*b must fit in int64
    assert (n - 1) * b < 2**63 - 1, "would overflow int64; use blocks"
    return (np.arange(n, dtype=np.int64) * np.int64(b)) % np.int64(x2), x2


def V_float(Y, x, n):
    """float64 evaluation, O(n), blocked so (block)*b never overflows int64.

    sum_{d=1}^{n-1} (n-d) B2[d] = n*sum_{d>=1} B2[d] - sum_{d>=1} d*B2[d]
    """
    x2 = x * x
    b = Y % x2
    if b == 0:                      # beta integral: {d beta} = 0 for all d
        return float(n * n)
    B = min(n, max(1, (2**62) // b))   # block length keeping j*b inside int64
    s1 = 0.0
    s2 = 0.0
    start = 0
    r0 = 0                          # r_start, exact Python int
    while start < n:
        m = min(B, n - start)
        j = np.arange(m, dtype=np.int64)
        r = (np.int64(r0) + j * np.int64(b)) % np.int64(x2)
        u = r.astype(np.float64) / x2
        B2 = u * u - u + (1.0 / 6.0)
        if start == 0:
            B2[0] = 0.0             # the d=0 term is excluded from both sums
        s1 += B2.sum()
        s2 += float(np.dot((j + start).astype(np.float64), B2))
        r0 = (r0 + m * b) % x2
        start += m
    return n + 12.0 * (n * s1 - s2)


def V_exact(Y, x, n):
    """exact Fraction evaluation, O(n) big-int ops. For verification only."""
    x2 = x * x
    b = Y % x2
    num = 0  # sum (n-d) * (r^2 - r*x2) , over d=1..n-1
    r = 0
    for d in range(1, n):
        r = (r + b) % x2
        num += (n - d) * (r * r - r * x2)
    # + sum (n-d) * x2^2/6  = x2^2/6 * n(n-1)/2
    tot = Fraction(num, x2 * x2) + Fraction(n * (n - 1), 2) * Fraction(1, 6)
    return n + 12 * tot


def cf_partial_quotients(Y, x, n_limit):
    """Partial quotients a_1.. and convergent denominators q_i of beta = Y/x^2,
    exact, stopping once q_i > n_limit (one past). Returns (a_list, q_list)
    with q_list[i] the denominator of the i-th convergent, q_0 = 1."""
    p, q = Y, x * x
    p %= q  # beta's fractional part; beta < 1 on the band anyway
    a_list, q_list = [], [1]
    qm1, qi = 0, 1
    while p and q_list[-1] <= n_limit:
        a = q // p
        a_list.append(a)
        qm1, qi = qi, a * qi + qm1
        q_list.append(qi)
        p, q = q - a * p, p
        if len(a_list) > 200:
            break
    return a_list, q_list


def max_a_upto(Y, x, n):
    """max partial quotient a_i over the i with q_{i-1} <= n, and k = #{i: q_i<=n}."""
    a_list, q_list = cf_partial_quotients(Y, x, n)
    k = sum(1 for q in q_list if q <= n)
    if not a_list:
        return 1, k
    return max(a_list[: max(k, 1)]), k
