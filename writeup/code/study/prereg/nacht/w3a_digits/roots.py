import cmath, sys
from math import pi, sqrt
from fractions import Fraction

def roots(coeffs):
    c = list(coeffs)
    while c and abs(c[-1]) < 1e-9: c.pop()
    deg = len(c) - 1
    if deg <= 0: return []
    lead = c[-1]; c = [x / lead for x in c]
    z = [(0.4 + 0.9j) ** k for k in range(deg)]
    for it in range(2000):
        nz = []
        for i in range(deg):
            num = sum(c[k] * z[i] ** k for k in range(deg + 1))
            den = 1
            for j in range(deg):
                if j != i: den *= (z[i] - z[j])
            nz.append(z[i] - num / den)
        if max(abs(a - b) for a, b in zip(z, nz)) < 1e-15: z = nz; break
        z = nz
    return z

