def sigma_k(n, k):
    s, d = 0, 1
    while d * d <= n:
        if n % d == 0:
            s += d ** k
            if d * d != n: s += (n // d) ** k
        d += 1
    return s

LIM = 505  # geeft 100 termen van F_5 en 20 termen van Laag 3 (G_5)!
E2_5 = [1] + [sigma_k(n, 1) % 5 for n in range(1, LIM)]

# 1) Extraheer Laag 1 -> F_5(q)
u = [0] * LIM
b = [2] + E2_5[1:]
for n in range(1, LIM):
    s = sum(b[k] * u[n - k] for k in range(1, n)) % 5
    u[n] = ((E2_5[n] - s) * 3) % 5
F5 = [u[5 * k + 1] for k in range((LIM - 1) // 5)]
L = len(F5)

# 2) Verifieer Stelling 3: q*F5'(q) + F5(q)*S3(q) == 0 (mod 5) tot q^99!
S3 = [0] + [sigma_k(k, 3) % 5 for k in range(1, L)]
ode_errs = 0
for n in range(L):
    lhs = (n * F5[n]) % 5
    rhs = (-sum(F5[k] * S3[n - k] for k in range(n))) % 5
    if lhs != rhs:
        ode_errs += 1
print(f"=== STELLING 3 (LAAG 2): q*F5' == -F5*S3 (mod 5) tot q^{L-1} ===")
print(f"  Aantal fouten: {ode_errs}  ({'100% EXACT!' if ode_errs == 0 else 'FOUT'})")

# 3) Deel P(q) = 3 * prod (1 - q^m)^{m^2 mod 5} weg -> ontmasker LAAG 3: G(q) = G_5(q^5)!
P = [3] + [0] * (L - 1)
for m in range(1, L):
    for _ in range((m * m) % 5):
        for i in range(L - 1, m - 1, -1):
            P[i] = (P[i] - P[i - m]) % 5

G = [0] * L
G[0] = (F5[0] * 2) % 5  # inv(3) = 2 mod 5
for n in range(1, L):
    s = sum(P[k] * G[n - k] for k in range(1, n + 1)) % 5
    G[n] = ((F5[n] - s) * 2) % 5

bad_G = [n for n in range(L) if (n % 5 != 0) and G[n] != 0]
G5 = [G[5 * j] for j in range(L // 5)]
print(f"\n=== ONTMASKERING VAN LAAG 3: F_5(q) = G_5(q^5) * 3 * prod(1-q^m)^(m^2 mod 5) ===")
print(f"  Fouten buiten n == 0 (mod 5): {len(bad_G)}  ({'100% PURE q^5-FUNCTIE!' if not bad_G else 'FOUT'})")
print(f"  Eerste 20 termen van G_5(q) mod 5: {G5}")
