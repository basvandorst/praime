"""Item (d): the discriminant/denominator of the rational approximation.
q_ex  = exact denominator of alpha = Y/x0^3 in lowest terms.
q_apx = least convergent denominator of alpha reproducing EVERY floor of the
        piece when alpha is replaced by the convergent (other coefficients exact).
Usage: disc.py Y out.json [stride]
"""
import sys, json
from math import gcd
from fractions import Fraction

def icbrt(n):
    r = int(round(n ** (1/3)))
    while r**3 > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r
def isqrt(n):
    r = int(n**0.5)
    while r*r > n: r -= 1
    while (r+1)**2 <= n: r += 1
    return r

def convergents(p, q):
    """convergents of p/q, as (a,b) pairs with b increasing"""
    a0, b0, a1, b1 = 0, 1, 1, 0
    x, y = p, q
    out = []
    while y:
        c = x // y
        a0, b0, a1, b1 = a1, b1, a0 + c*a1, b0 + c*b1
        out.append((a1, b1))
        x, y = y, x - c*y
    return out

def main():
    Y = int(sys.argv[1]); out = sys.argv[2]
    stride = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    xmax = isqrt(Y); x0 = icbrt(Y); res = []; k = 0
    while x0 <= xmax:
        ell = max(2, icbrt(x0**4 // Y)); D = x0**3
        if k % stride == 0:
            g = gcd(Y, D); q_ex = D // g
            floors = [(Y*(x0*x0 - x0*t + t*t)) // D for t in range(ell)]
            q_apx = None
            for a, q in convergents(Y % D if False else Y, D):
                den = x0*x0*q
                good = all((Y*x0*q - Y*t*q + a*t*t*x0*x0) // den == floors[t]
                           for t in range(ell))
                if good: q_apx = q; break
            res.append(dict(x0=x0, ell=ell, q_ex=q_ex, q_apx=q_apx,
                            logq_ex=len(bin(q_ex))-2, nconv=len(convergents(Y, D))))
        x0 += ell; k += 1
    json.dump(dict(Y=Y, pieces=res), open(out, 'w'))
    print("sampled", len(res), "pieces")

main()
