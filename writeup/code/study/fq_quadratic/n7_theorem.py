"""General prime n, d = 2n - 2:  only W_0..W_3 enter identity (1):
off = q^(n-1) W0 - q^(n-2)(W0+W1) - q^(n-2)(W0+W1+W2) + q^(n-3)(W0+W1+W2+W3),   D = I_n A(2n-2),
A(2n-2) = q^(2n-2) - q^(2n-3) - q^(n-2) + q^(n-3)  (n >= 4).
W0 = I(I-1), W1 = -q I, W2 = q W0 + (q-1) W1, W3 = -q^3 I + (1/n^2) sum_h (a_n - a_1)^2 over squarefree cubics,
a_n = Dickson polynomial D_n(a, q): a_{m+1} = a a_m - q a_{m-1}, a_0 = 2, a_1 = a.
Moments: q M_{2k}/(q^2 (q-1)) = P_{2k}(q) (Birch; fitted exactly, held out 3 primes):
"""
from sympy import symbols, Rational, expand, factor, together, fraction, Poly, divisor_sigma
q, tau, a16 = symbols('q tau a16')
a = symbols('a')
P = {2: q**2 - 1, 4: 2*q**3 - 3*q - 1, 6: 5*q**4 - 9*q**2 - 5*q - 1, 8: 14*q**5 - 28*q**3 - 20*q**2 - 7*q - 1,
     10: 42*q**6 - 90*q**4 - 75*q**3 - 35*q**2 - 9*q - 1 - tau,
     12: 132*q**7 - 297*q**5 - 275*q**4 - 154*q**3 - 54*q**2 - 11*q - 1 - 11*q*tau,
     14: 429*q**8 - 1001*q**6 - 1001*q**5 - 637*q**4 - 273*q**3 - 77*q**2 - 13*q - 1 - 77*q**2*tau - a16}

def dickson(n):
    x0, x1 = 2, a
    for _ in range(n - 1): x0, x1 = x1, expand(a * x1 - q * x0)
    return x1

def I_n(n):  # prime n
    return (q**n - q) / n

def theorem(n):
    I = I_n(n)
    W0 = I * (I - 1); W1 = -q * I; W2 = q * W0 + (q - 1) * W1
    poly = Poly(expand((dickson(n) - a) ** 2), a)
    S = 0
    for (deg,), coef in poly.terms():
        assert deg % 2 == 0 and deg <= 2 * n
        if deg == 0: S += coef * q**2 * (q - 1)          # M_0 = number of squarefree cubics
        else: S += coef * q * (q - 1) * P[deg]
    W3 = -q**3 * I + S / n**2
    off = q**(n-1) * W0 - q**(n-2) * (W0 + W1) - q**(n-2) * (W0 + W1 + W2) + q**(n-3) * (W0 + W1 + W2 + W3)
    D = I * (q**(2*n-2) - q**(2*n-3) - q**(n-2) + q**(n-3))
    return together(-off / D)   # = 1 - V'

def cusp16(nmax):
    N = nmax + 1; poly = [0] * N; poly[0] = 1
    for k in range(1, N):
        for _ in range(24):
            for i in range(N - 1, k - 1, -1): poly[i] -= poly[i - k]
    delta = [0] + poly[:N - 1]
    E4 = [1] + [240 * int(divisor_sigma(m, 3)) for m in range(1, N)]
    out = [0] * N
    for i in range(N):
        if delta[i]:
            for j in range(N - i): out[i + j] += delta[i] * E4[j]
    return delta, out

if __name__ == '__main__':
    delta, f16 = cusp16(31)
    for n in (5, 7):
        E = theorem(n); num, den = fraction(E)
        print('n = %d:  1 - V\'(q; %d, %d) = [%s] / [%s]' % (n, n, 2*n-2, factor(num), factor(den)))
        for qq in (3, 5, 7, 11, 13):
            v = E.subs({q: qq, tau: delta[qq], a16: f16[qq]})
            print('   q = %2d (tau = %d, a16 = %d):  1 - V\' = %s = %.7f   V\' = %.7f' % (qq, delta[qq], f16[qq], v, float(v), 1 - float(v)))
    print('known exact: V\'(3;5,8) = 9/11, V\'(5;5,8) = 32623/40612, V\'(7;5,8) = 6734/8403, V\'(3;7,12) = 24417/28418')
    print('tau(q):', [delta[p] for p in (3,5,7,11,13)], ' a16(q):', [f16[p] for p in (3,5,7,11,13)])
