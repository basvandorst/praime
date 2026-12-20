import math


def mobius(n):
    r, d = 1, 2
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


def rho(n):
    r, m, d = 1, n, 2
    while d * d <= m:
        if m % d == 0:
            while m % d == 0:
                m //= d
            r *= 1 - d
        d += 1
    if m > 1:
        r *= 1 - m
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

Sig1 = sum(totient(N) / (2.0 ** N - 2.0) for N in range(2, 400))

logC2 = 0.0
logC3 = 0.0
logPhi = math.log(28.0 / 27.0)
logk0 = math.log(64.0 / 81.0)
for d in range(2, DMAX + 1):
    x = 2.0 ** (-d)
    logC2 += I[d] * math.log1p(-x * x / (1 - x) ** 2)
    if d >= 3:
        logC3 += I[d] * math.log1p(x * x * (-6.0 + 4.0 * x - x * x) / (1 - x) ** 4)
        logPhi += I[d] * math.log1p((6.0 * x * x - 3.0 * x ** 3) / (1 - 4 * x))
        logk0 += I[d] * math.log1p(4.0 * x * x / (1 - 4 * x))

S0 = 4 * math.exp(logC2)
C3 = math.exp(logC3)
Phi = math.exp(logPhi)
k0 = math.exp(logk0)
M = 4 * C3 * Phi
Chat = k0 / (S0 * S0)

print("S0 =", repr(S0), " M =", repr(M))
print("kappa0 = (64/81) prod (1+alpha_d)^I(d) =", repr(k0))
print("Chat = kappa0/S0^2                     =", repr(Chat), " (section 12 value 0.10016511231755822)")
print("C3*Chat =", repr(C3 * Chat))

L1 = -2.0
L2 = 0.0
for d in range(2, DMAX + 1):
    q = 2.0 ** d
    w = (2 * q - 3) / (q - 1) ** 2
    L1 += (I[d] * d) * w - 2.0
    L2 += (I[d] * d * (d - 1)) * w - (I[d] * d * d) * w * w - 2.0 * (d - 1)

print()
print("Lambda1 direct =", repr(L1), "   -2-2Sigma1 =", repr(-2.0 - 2.0 * Sig1))


def h(J):
    return (-J ** 3 + 18 * J * J - 77 * J + 72) / 6.0


L2c = 2.0 + 2.0 * Sig1
for N in range(2, 400):
    G = 0.0
    for J in range(1, N + 1):
        if N % J == 0:
            k = N // J
            G += mobius(k) * k * h(J)
    L2c += 2.0 ** (N + 1) / (2.0 ** N - 2.0) ** 2 * G if N < 1000 else 0.0
print("Lambda2 direct =", repr(L2), "   closed form =", repr(L2c), "   diff =", repr(L2 - L2c))

Aq = S0 * S0 * math.exp(0.0)
Acf = 0.5
Bcf = 4.5 + 2 * Sig1
Ccf = 8.0 + 4 * Sig1 + L2 / 2 + 2 * (1 + Sig1) ** 2
print()
print("A = 1/2")
print("B = 9/2 + 2 Sigma1            =", repr(Bcf))
print("C = 8+4Sigma1+L2/2+2(1+S1)^2  =", repr(Ccf), "  (section 12 DP value 16.648252638)")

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
    for kk0 in range(KMAX + 1):
        v = x[kk0]
        if v == 0.0:
            continue
        for j in range(jmax + 1):
            kk = kk0 + d * j
            if kk > KMAX:
                break
            new[kk] += v * coef[j]
    x = new

psi = [0.0] * (KMAX + 1)
psi[0] = 64.0 / 81.0
psi[2] = 80.0 / 81.0
for d in range(3, KMAX + 1):
    q = 2.0 ** d
    al = 4.0 / (q * (q - 4))
    be = (2 * q - 3) / (q * (q - 4))
    nn = I[d]
    jmax = min(nn, KMAX // d)
    t = math.exp(nn * math.log1p(al))
    coef = [t]
    for j in range(1, jmax + 1):
        t = t * (nn - j + 1) * (be / (1.0 + al)) / j
        coef.append(t)
    new = [0.0] * (KMAX + 1)
    for kk0 in range(KMAX + 1):
        v = psi[kk0]
        if v == 0.0:
            continue
        for j in range(jmax + 1):
            kk = kk0 + d * j
            if kk > KMAX:
                break
            new[kk] += v * coef[j]
    psi = new

print()
print("Psi(z) = kappa0 X(z) ?   psi_k / x_k against kappa0:")
for k in [0, 2, 3, 5, 10, 25, 50, 100, 150, 200]:
    print("  k=%3d  psi/x = %.15f  ratio/kappa0 - 1 = %.2e" % (k, psi[k] / x[k], psi[k] / x[k] / k0 - 1))

Q4 = {}
for line in open("q4d_final_table.txt"):
    f = line.split()
    if len(f) == 5 and f[0].isdigit():
        Q4[int(f[0])] = float(f[3].replace("E", "e"))

sumS2 = {}
for m in range(6, 26):
    n = m + 2
    Bm = sum(x[k] * 2.0 ** (-k) for k in range(0, KMAX + 1))
    Bmm = sum(x[k] * 2.0 ** (-k) for k in range(0, m + 1))
    Tm = sum(x[0:m + 1])
    sumS2[n] = S0 * S0 * (2.0 ** m * Bmm - Tm)

Iex = {}
for d in range(1, 40):
    s = 0
    for e in range(1, d + 1):
        if d % e == 0:
            s += mobius(e) * 2 ** (d // e)
    Iex[d] = s // d

c1 = 20 + 16 * Sig1
d2D = -8.0 - 16.0 * (1 + Sig1) ** 2 - 4.0 * L2
print()
print("c  = 20 + 16 Sigma1        =", repr(c1))
print("d2 of 8 + 4 base D  = -8 - 16(1+Sigma1)^2 - 4 Lambda2 =", repr(d2D))
print("   cross-check 56 + 32 Sigma1 - 8 C =", repr(56 + 32 * Sig1 - 8 * Ccf))
print()
print("   n    8+4 base D exact     4 - c/n + d2/n^2      (exact - 4 + c/n) n^2")
for n in sorted(Q4):
    if n not in sumS2:
        continue
    base = Iex[n] ** 2 / 2.0 ** n
    D = Q4[n] / 2.0 ** (2 * n) - sumS2[n] / 2.0 ** n
    k8 = 8 + 4 * base * D
    print("  %2d   %16.9f  %16.9f   %12.4f" % (n, k8, 4 - c1 / n + d2D / n / n, (k8 - 4 + c1 / n) * n * n))

ing = {}
for line in open("INGREDIENTS.txt"):
    f = line.replace("=", " ").split()
    if f and f[0] == "INGREDIENTS":
        rec = {}
        for i, tok in enumerate(f):
            if tok in ("I", "base", "nadm", "sumA", "sumA2", "sumSA", "sumS2", "kappa"):
                rec[tok] = float(f[i + 1])
        ing[int(f[2])] = rec

k27 = {"I": 4971008.0, "sumS2": 560642884.0437, "sumSA": 103220357975578.9369,
       "sumA2": None, "kappa": 2.63710}

print()
print("the S-weighted sum rule:  sum_h S E = kappa_sr * base * sum_h S^2 / 2^n")
print("   n      kappa_sr      -8 kappa_sr M")
rows = []
for n in sorted(ing):
    Iv = ing[n]["I"]
    base = Iv * Iv / 2.0 ** n
    s2 = ing[n]["sumS2"]
    sse = ing[n]["sumSA"] - base * s2
    ksr = sse / (base * s2) * 2.0 ** n
    rows.append((n, ksr))
n = 27
base = k27["I"] ** 2 / 2.0 ** 27
sse = k27["sumSA"] - base * k27["sumS2"]
rows.append((27, sse / (base * k27["sumS2"]) * 2.0 ** 27))
for n, ksr in rows:
    print("  %2d   %12.6f   %12.4f" % (n, ksr, -8 * ksr * M))

print()
print("kappa_pred exactly from the ingredients, against 8 + 4 base D and the asymptote")
print("   n   kappa_pred   8+4baseD   difference   -8 ksr M/n^2    (kp-4+c/n)n^2")
for n in sorted(ing):
    if n not in sumS2 or n not in Q4:
        continue
    Iv = ing[n]["I"]
    base = Iv * Iv / 2.0 ** n
    nadm = ing[n]["nadm"]
    s2 = ing[n]["sumS2"]
    ssa = ing[n]["sumSA"]
    sumA2pred = 2 * Iv * (Iv - 1) + base * base * Q4[n] / 2.0 ** n
    kp = (sumA2pred - 2 * base * ssa + base * base * s2) / (nadm * base)
    D = Q4[n] / 2.0 ** (2 * n) - sumS2[n] / 2.0 ** n
    k8 = 8 + 4 * base * D
    ksr = (ssa - base * s2) / (base * s2) * 2.0 ** n
    print("  %2d  %10.6f  %10.6f  %10.6f  %12.6f  %12.3f"
          % (n, kp, k8, kp - k8, -8 * ksr * M / n / n, (kp - 4 + c1 / n) * n * n))

print()
print("measured kappa against the derived two-term asymptote")
print("   n   kappa meas   4 - c/n    (meas - 4 + c/n) n^2   minus d2D   minus d2D and sumrule")
for n in sorted(ing):
    km = ing[n]["kappa"]
    Iv = ing[n]["I"]
    base = Iv * Iv / 2.0 ** n
    ksr = (ing[n]["sumSA"] - base * ing[n]["sumS2"]) / (base * ing[n]["sumS2"]) * 2.0 ** n
    r = (km - 4 + c1 / n) * n * n
    print("  %2d  %10.6f  %9.6f  %14.3f  %14.3f  %14.3f"
          % (n, km, 4 - c1 / n, r, r - d2D, r - d2D + 8 * ksr * M))

print()
print("the divisor part terminates at 1/n^2: 8 + 4 base D = 4 - c/n + d2D/n^2 up to the")
print("exponentially small deficit of I(n) and the remainder r of the quadruple asymptotic")
print("   n    raw residual    minus I(n) deficit    d2D     difference")
for n in sorted(Q4):
    if n not in sumS2:
        continue
    m = n - 2
    base = Iex[n] ** 2 / 2.0 ** n
    D = Q4[n] / 2.0 ** (2 * n) - sumS2[n] / 2.0 ** n
    k8 = 8 + 4 * base * D
    raw = (k8 - 4 + c1 / n) * n * n
    eps = 1.0 - n * Iex[n] / 2.0 ** n
    corr = 8 * (2 * eps - eps * eps) * (0.5 * m * m + Bcf * m + Ccf)
    print("  %2d  %14.6f  %18.6f  %12.6f  %10.2e" % (n, raw, raw - corr, d2D, raw - corr - d2D))
