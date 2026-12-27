"""Theory for idea 41: information per zero in the truncated explicit formula.
No prime data, no zero data beyond the counting function: pure derivation support.

Model.  The truncated point form of the explicit formula at x is
    Z_T(x) = -2 sum_{0<gamma<=T} cos(gamma ln x),
and  Z_T(x)/sqrt(x)  is the deviation of the smoothed von Mangoldt density from 1,
so the relative perturbation of the local prime density carried by the zeros below T is
    delta_T(x) = |Z_T(x)|_rms / sqrt(x) = sqrt(2 n(T)/x),   n(T) = #{0<gamma<=T},
because 2 sum of n cosines with equidistributed phases has mean square 2n.
The next-gap law given the local density is geometric with success s = 1/ln x
(after the residues: s = s_z); a relative perturbation delta of s costs
    KL = (1/2) (s delta)^2 I(s) = delta^2 / (2(1-s))  nats,  I(s) = 1/(s^2(1-s)),
so the mutual information carried by all zeros below T is
    I(T) ~ delta_T^2 / (2 ln 2) = n(T) / (x ln 2)   bits per gap  (1-s ~ 1).
That is 1/(x ln 2) bits per zero, independent of T: the zeros pay a flat rate.
"""
import math, json, sys

def NT(T):
    return T / (2 * math.pi) * math.log(T / (2 * math.pi * math.e)) + 7 / 8 if T > 7 else 0.0

def I_bits(n, x):
    return n / (x * math.log(2))

if __name__ == '__main__':
    x = 1e12
    rows = []
    for T in [10, 20, 50, 100, 300, 1000, 3000, 10000, 33190, 74921, 1e5]:
        n = NT(T)
        rows.append(dict(T=T, n_RvM=n, I_bits=I_bits(n, x)))
        print('T=%9g  n(T)=%10.1f  I=%.3e bits' % (T, n, I_bits(n, x)))
    # heights where I(T) = 1 bit and where n(T) = x/ln x
    def solve(target):
        lo, hi = 10.0, 1e15
        for _ in range(200):
            m = (lo + hi) / 2
            if NT(m) < target: lo = m
            else: hi = m
        return (lo + hi) / 2
    t1 = solve(x * math.log(2))
    t2 = solve(x / math.log(x))
    print('one bit at T = %.4g = %.3f x' % (t1, t1 / x))
    print('n(T) = x/ln x at T = %.4g = %.4f x  (idea 41 threshold p/log p)' % (t2, t2 / x))
    print('A2 check (x=2e9, n=50): I = %.2e bits  (section 2 row: 4e-8)' % I_bits(50, 2e9))
    json.dump(dict(rows=rows, T_one_bit=t1, T_one_bit_over_x=t1 / x,
                   T_n_eq_x_over_logx=t2, A2_check=I_bits(50, 2e9)),
              open('theory.json', 'w'), indent=1)
