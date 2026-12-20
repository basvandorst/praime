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
    r = n
    m = n
    d = 2
    while d * d <= m:
        if m % d == 0:
            while m % d == 0:
                m //= d
            r -= r // d
        d += 1
    if m > 1:
        r -= r // m
    return r


DMAX = 160
KMAX = 140

I = {}
for d in range(1, DMAX + 1):
    s = 0
    for e in range(1, d + 1):
        if d % e == 0:
            s += mobius(e) * 2 ** (d // e)
    I[d] = s // d

logC3 = 0.0
logPhi = math.log(28.0 / 27.0)
logChat = math.log(16.0 / 9.0) - 3.0
for d in range(3, DMAX + 1):
    x = 2.0 ** (-d)
    logC3 += I[d] * math.log1p(x * x * (-6.0 + 4.0 * x - x * x) / (1 - x) ** 4)
    logPhi += I[d] * math.log1p((6.0 * x * x - 3.0 * x ** 3) / (1 - 4 * x))
    logChat += I[d] * math.log1p(x * (2.0 + x) / (1 - 4 * x)) - 2.0 / d

C3 = math.exp(logC3)
Phi = math.exp(logPhi)
Chat = math.exp(logChat)
M = 4 * C3 * Phi

print("C3   =", repr(C3))
print("Phi  =", repr(Phi))
print("Chat =", repr(Chat))
print("M    =", repr(M))
print("C3*Chat        =", repr(C3 * Chat), "   1/16 =", 1 / 16)
print("Phi - 4*M*Chat =", repr(Phi - 4 * M * Chat))

Sdirect = 0.0
for d in range(3, DMAX + 1):
    x = 2.0 ** (-d)
    Sdirect += (I[d] * d) * x * (2.0 - 3.0 * x) / (1 - x) ** 2 - 2.0

SigPhi = 0.0
for N in range(2, 300):
    SigPhi += totient(N) / (2.0 ** N - 2.0) if N < 1000 else 0.0

Sclosed = 8.0 / 9.0 - 2.0 * SigPhi
print()
print("Sigma = sum_{N>=2} phi(N)/(2^N-2) =", repr(SigPhi))
print("S direct  =", repr(Sdirect))
print("S closed  =", repr(Sclosed))
print("difference=", repr(Sdirect - Sclosed))

Aprime_over_C = 10.0 / 9.0 - 4.0 + Sdirect
Aprime = Aprime_over_C * Chat
print()
print("A'(1)/Chat closed = -2-2Sigma =", repr(-2.0 - 2.0 * SigPhi), "  direct =", repr(Aprime_over_C))
print("A'(1) =", repr(Aprime))

a_abs = 1.5 * Chat
b_abs = 7.5 * Chat - 3 * Aprime
print()
print("a_abs = 1.5 Chat            =", repr(a_abs))
print("b_abs = 7.5 Chat - 3 A'(1) =", repr(b_abs), " = Chat*(27/2+6Sigma) =", repr(Chat * (13.5 + 6 * SigPhi)))
print("a_rel = a_abs/Phi          =", repr(a_abs / Phi), "  3/(8M) =", repr(3.0 / (8 * M)))
print("b_rel = b_abs/Phi          =", repr(b_abs / Phi), "  (27/2+6Sigma)/(4M) =", repr((13.5 + 6 * SigPhi) / (4 * M)))
print("b_rel - 5/4                =", repr(b_abs / Phi - 1.25))

psi = [0.0] * (KMAX + 1)
psi[0] = 64.0 / 81.0
psi[2] = 80.0 / 81.0
for d in range(3, KMAX + 1):
    x = 2.0 ** (-d)
    alpha = 4.0 * x * x / (1 - 4 * x)
    beta = x * (2.0 - 3.0 * x) / (1 - 4 * x)
    nn = I[d]
    jmax = min(nn, KMAX // d)
    t = math.exp(nn * math.log1p(alpha))
    coef = [t]
    for j in range(1, jmax + 1):
        t = t * (nn - j + 1) * (beta / (1.0 + alpha)) / j
        coef.append(t)
    new = [0.0] * (KMAX + 1)
    for k in range(KMAX + 1):
        v = psi[k]
        if v == 0.0:
            continue
        for j in range(jmax + 1):
            kk = k + d * j
            if kk > KMAX:
                break
            new[kk] += v * coef[j]
    psi = new

print()
print("psi_k against Chat*(k+1) - A'(1):")
for k in [10, 20, 30, 40, 60, 80, 100, 120, 140]:
    p = Chat * (k + 1) - Aprime
    print("  k=%3d  psi=%.12f  pred=%.12f  diff=%.3e" % (k, psi[k], p, psi[k] - p))

Eexact = {}
for line in open("q4d_final_table.txt"):
    f = line.split()
    if len(f) == 5 and f[0].isdigit():
        Eexact[int(f[0])] = float(f[4])

print()
print("  n   m    -E/2^m exact     3*(partial+tail)    difference")
for n in sorted(Eexact):
    m = n - 2
    partial = sum(psi[0:m])
    tail = sum(psi[m + j] * 2.0 ** (-j) for j in range(0, 60))
    predv = 3.0 * (partial + tail)
    exact = -Eexact[n] / 2.0 ** m
    print("  %2d  %2d  %16.9f  %16.9f  %12.6f" % (n, m, exact, predv, exact - predv))

print()
print("residual of -E/2^m after subtracting the closed-form m^2 and m terms:")
for n in sorted(Eexact):
    m = n - 2
    exact = -Eexact[n] / 2.0 ** m
    print("  n=%2d  resid = %.6f" % (n, exact - a_abs * m * m - b_abs * m))
