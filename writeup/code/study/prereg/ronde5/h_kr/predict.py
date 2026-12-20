from fractions import Fraction
from decimal import Decimal, getcontext
from consts import irr, S0, M, x_coeffs
import sys

getcontext().prec = 60


def mul(a, b, K):
    c = [Fraction(0)] * (K + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(0, K + 1 - i):
                if b[j]:
                    c[i + j] += x * b[j]
    return c


def binom_series(I, wt, e, K):
    s = [Fraction(0)] * (K + 1)
    c = Fraction(1)
    for j in range(0, K // e + 1):
        if j > I:
            break
        if j > 0:
            c = c * (I - j + 1) / j * wt
        s[e * j] = c
    return s


def series(K):
    W = [Fraction(0)] * (K + 1); W[0] = Fraction(1)
    WP = [Fraction(0)] * (K + 1); WP[0] = Fraction(1)
    L = [Fraction(0)] * (K + 1)
    for e in range(2, K + 1):
        q = 2 ** e
        I = irr(e)
        w = Fraction(1, q - 2)
        W = mul(W, binom_series(I, w, e, K), K)
        WP = mul(WP, binom_series(I, Fraction(1, (q - 2) * (q - 1)), e, K), K)
        a = Fraction(e * (q - 2), q - 1)
        for j in range(1, K // e + 1):
            L[e * j] += I * a * (-1) ** (j - 1) * w ** j
    WL = mul(W, L, K)
    G = [WL[k] - 2 * W[k] + 2 * WP[k] for k in range(K + 1)]
    return W, WP, G


def D(fr):
    return Decimal(fr.numerator) / Decimal(fr.denominator)


KMAX = 26
W, WP, G = series(KMAX)
x = x_coeffs(KMAX + 2)

if __name__ == "__main__":
    print("n  I  base  agg_pred=sum_d w_d Vdiag  agg/base  kappa_sr_diag")
    for n in range(10, KMAX + 4):
        m = n - 2
        K = m - 1
        I = irr(n)
        q = 2 ** n
        sW = sum(W[:K + 1]); sWP = sum(WP[:K + 1]); sG = sum(G[:K + 1])
        Xr = sWP - sW / I + Fraction(q, n * n * I * I) * sG
        Ysum = sum(x[k] * (2 ** (m - k) - 1) for k in range(0, m))
        ratio = D(Xr) * q / (S0 * D(Ysum))
        ksr = q * (ratio - 1)
        agg = Fraction(q, n * n) * sG
        base = Fraction(I * I, q)
        print(n, I, "%.6f" % float(base), "%.10e" % float(agg), "%.6f" % float(agg / base), "%.6f" % float(ksr))
    print()
    print("per-degree predicted sum_{deg d=k} w_d Vdiag(d) / (2^n/n^2) = G_k, and W_k, S0*W_k")
    for k in range(0, KMAX + 1):
        print(k, "%.12f" % float(G[k]), "%.12f" % float(W[k]), "%.12f" % float(S0 * D(W[k])))
