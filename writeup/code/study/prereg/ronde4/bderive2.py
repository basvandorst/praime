import math


def mobius(n):
    r = 1
    d = 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            if n % d == 0:
                return 0
            r = -r
        d += 1
    if n > 1:
        r = -r
    return r


def totient(n):
    r, m, d = n, n, 2
    while d * d <= m:
        if m % d == 0:
            while m % d == 0:
                m //= d
            r -= r // d
        d += 1
    if m > 1:
        r -= r // m
    return r


DMAX = 240
KMAX = 200

I = {}
for d in range(1, DMAX + 1):
    s = 0
    for e in range(1, d + 1):
        if d % e == 0:
            s += mobius(e) * 2 ** (d // e)
    I[d] = s // d

Sigma = sum(totient(N) / (2.0 ** N - 2.0) for N in range(2, 300))

logC2 = 0.0
logY1 = -2.0
for d in range(2, DMAX + 1):
    x = 2.0 ** (-d)
    logC2 += I[d] * math.log1p(-x * x / (1 - x) ** 2)
    logY1 += I[d] * math.log1p((2 * x - 3 * x * x) / (1 - 2 * x) ** 2) - 2.0 / d

C2 = math.exp(logC2)
S0 = 4 * C2
Y1 = math.exp(logY1)

print("S0        =", repr(S0))
print("S0^2      =", repr(S0 * S0))
print("Y(1)      =", repr(Y1))
print("S0^2 Y(1) =", repr(S0 * S0 * Y1), "   (claim: exactly 1)")

Ylog = -2.0
for d in range(2, DMAX + 1):
    q = 2.0 ** d
    x = 2.0 ** (-d)
    Ylog += (I[d] * d) * x * (2.0 - 3.0 * x) / (1 - x) ** 2 - 2.0
print()
print("Y'(1)/Y(1) direct   =", repr(Ylog))
print("-2 - 2 Sigma        =", repr(-2.0 - 2.0 * Sigma))
print("Sigma               =", repr(Sigma))

Aclosed = S0 * S0 * Y1 / 2
Bclosed = S0 * S0 * (2.5 * Y1 - Y1 * Ylog)
print()
print("A = S0^2 Y(1)/2        =", repr(Aclosed), "  claim 1/2")
print("B = S0^2(5/2 Y - Y')   =", repr(Bclosed), "  claim 9/2+2Sigma =", repr(4.5 + 2 * Sigma))

x = [0.0] * (KMAX + 1)
x[0] = 1.0
for d in range(2, KMAX + 1):
    q = 2.0 ** d
    e = (2 * q - 3) / (q - 2) ** 2
    nn = I[d]
    jmax = min(nn, KMAX // d)
    coef = [1.0]
    t = 1.0
    for j in range(1, jmax + 1):
        t = t * (nn - j + 1) * e / j
        coef.append(t)
    new = [0.0] * (KMAX + 1)
    for k in range(KMAX + 1):
        v = x[k]
        if v == 0.0:
            continue
        for j in range(jmax + 1):
            kk = k + d * j
            if kk > KMAX:
                break
            new[kk] += v * coef[j]
    x = new

Yp = Y1 * Ylog
print()
print("x_k against Y(1)(k+1) - Y'(1):")
for k in [10, 20, 40, 60, 80, 100, 140, 180]:
    p = Y1 * (k + 1) - Yp
    print("  k=%3d  x=%.12f  pred=%.12f  diff=%.3e" % (k, x[k], p, x[k] - p))

G = {}
for m in range(1, KMAX - 60):
    partial = sum(x[0:m + 1])
    tail = sum(x[m + j] * 2.0 ** (-j) for j in range(1, 60))
    G[m] = S0 * S0 * (partial + tail)

print()
print("A, B, C extracted from G(m) = S0^2 (partial + tail), exact identity:")
for m in [20, 40, 60, 80, 100, 120]:
    d2 = G[m + 1] - 2 * G[m] + G[m - 1]
    d1 = G[m + 1] - G[m]
    Aest = d2 / 2
    Best = d1 - Aest * (2 * m + 1)
    Cest = G[m] - Aest * m * m - Best * m
    print("  m=%3d  A=%.12f  B=%.12f  C=%.9f" % (m, Aest, Best, Cest))

print()
print("closed forms:  A = 1/2   B = 9/2+2Sigma = %.12f" % (4.5 + 2 * Sigma))

sumS2 = {}
for m in range(6, 26):
    n = m + 2
    B_n = sum(x[k] * 2.0 ** (-k) for k in range(0, KMAX + 1))
    Bm = sum(x[k] * 2.0 ** (-k) for k in range(0, m + 1))
    Tm = sum(x[0:m + 1])
    sumS2[n] = S0 * S0 * (2.0 ** m * Bm - Tm)

print()
print("sum_h S^2 from the divisor DP, against INGREDIENTS.txt:")
ing = {}
for line in open("INGREDIENTS.txt"):
    f = line.replace("=", " ").split()
    if not f:
        continue
    if f[0] == "INGREDIENTS":
        nn = int(f[2])
        for i, tok in enumerate(f):
            if tok == "sumS2":
                ing[nn] = float(f[i + 1])
for n in sorted(ing):
    if n in sumS2:
        print("  n=%2d  DP=%.10e  engine=%.10e  ratio=%.12f" % (n, sumS2[n], ing[n], sumS2[n] / ing[n]))

Q4 = {}
for line in open("q4d_final_table.txt"):
    f = line.split()
    if len(f) == 5 and f[0].isdigit():
        Q4[int(f[0])] = float(f[3].replace("E", "e"))

M = 0.0
logC3 = 0.0
logPhi = math.log(28.0 / 27.0)
for d in range(3, DMAX + 1):
    xx = 2.0 ** (-d)
    logC3 += I[d] * math.log1p(xx * xx * (-6.0 + 4.0 * xx - xx * xx) / (1 - xx) ** 4)
    logPhi += I[d] * math.log1p((6.0 * xx * xx - 3.0 * xx ** 3) / (1 - 4 * xx))
M = 4 * math.exp(logC3) * math.exp(logPhi)

P_cf = -1.0
Q_cf = -9.0 - 4 * Sigma
print()
print("M =", repr(M), "  4M =", repr(4 * M))
print("P closed = A - 4Ma = 1/2 - 3/2 = -1")
print("Q closed = B - 4Mb = -9 - 4Sigma =", repr(Q_cf))
print("c_kappa  = 20 + 16 Sigma =", repr(20 + 16 * Sigma), "   lambda units", repr(5 + 4 * Sigma))
print()
print("end to end, exact:  D(n) q^n = Q4/q^n - sum_h S^2  against  P m^2 + Q m + R")
print("   n   m      D(n) q^n        P m^2 + Q m        difference (-> R)")
prev = None
for n in sorted(Q4):
    m = n - 2
    if n not in sumS2:
        continue
    Dq = Q4[n] / 2.0 ** n - sumS2[n]
    model = P_cf * m * m + Q_cf * m
    diff = Dq - model
    print("  %2d  %2d  %16.6f  %16.6f  %14.6f%s" % (n, m, Dq, model, diff, "" if prev is None else "   delta %+.6f" % (diff - prev)))
    prev = diff
