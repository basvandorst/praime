from decimal import Decimal, getcontext
from consts import irr, S0, M

getcontext().prec = 45
K = 240


def times_binom(s, I, wt, e):
    out = s[:]
    c = Decimal(1)
    for j in range(1, K // e + 1):
        if j > I:
            break
        c = c * (I - j + 1) / j * wt
        sh = e * j
        for k in range(K, sh - 1, -1):
            out[k] += c * s[k - sh]
    return out


W = [Decimal(0)] * (K + 1); W[0] = Decimal(1)
WP = W[:]; X = W[:]
L = [Decimal(0)] * (K + 1)
for e in range(2, K + 1):
    q = 2 ** e
    I = irr(e)
    w = Decimal(1) / (q - 2)
    W = times_binom(W, I, w, e)
    WP = times_binom(WP, I, Decimal(1) / ((q - 2) * (q - 1)), e)
    X = times_binom(X, I, Decimal(2 * q - 3) / ((q - 2) ** 2), e)
    a = Decimal(e * (q - 2)) / (q - 1)
    for j in range(1, K // e + 1):
        L[e * j] += I * a * (-1) ** (j - 1) * w ** j
WL = [sum(W[i] * L[k - i] for i in range(k + 1)) for k in range(K + 1)]
G = [WL[k] - 2 * W[k] + 2 * WP[k] for k in range(K + 1)]
Xhalf = sum(X[k] / Decimal(2) ** k for k in range(K + 1))
print("S0^2 X(1/2)/4 =", S0 * S0 * Xhalf / 4, " M =", M)
print("S0 WP(2)      =", S0 * sum(WP[k] * Decimal(2) ** k for k in range(K + 1)))
for m in [20, 40, 60, 80, 100, 120, 140, 160]:
    n = m + 2
    R2 = sum(X[:m + 1]) + sum(X[m + j] / Decimal(2) ** j for j in range(1, K - m + 1))
    Tl = Decimal(2) ** n * S0 * sum(WP[k] for k in range(m, K + 1))
    num = S0 * sum(G[k] - n * W[k] for k in range(m)) + S0 * S0 * R2 - Tl
    print(m, num / M, "  pieces: S0 sumG", S0 * sum(G[:m]), " S0 n sumW", S0 * n * sum(W[:m]), " S0^2 R2", S0 * S0 * R2, " Tl", Tl)
