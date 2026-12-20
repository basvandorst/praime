def sigma1(n):
    s, d = 0, 1
    while d * d <= n:
        if n % d == 0:
            s += d + (0 if d * d == n else n // d)
        d += 1
    return s

LIM = 500
E2 = [1] + [sigma1(n) % 5 for n in range(1, LIM)]

# Bouw de twee ijle Rogers-Ramanujan theta-reeksen A(q^5) en q*B(q^5) (slechts ~12 termen!)
A5 = [0] * LIM
qB5 = [0] * LIM
for k in range(-20, 21):
    sgn = (-1 if (k & 1) else 1) % 5
    eA = 5 * (5 * k * k + k) // 2
    eB = 1 + 5 * (5 * k * k + 3 * k) // 2
    if 0 <= eA < LIM: A5[eA] = (A5[eA] + sgn) % 5
    if 0 <= eB < LIM: qB5[eB] = (qB5[eB] + sgn) % 5

Num = [(A5[i] + 3 * qB5[i]) % 5 for i in range(LIM)]
Den = [(A5[i] - 3 * qB5[i]) % 5 for i in range(LIM)]

# Check E2(q) * Den(q) == Num(q) (mod 5) voor ALLE 0 <= n < 500!
errs = 0
for n in range(LIM):
    lhs = sum(E2[k] * Den[n - k] for k in range(n + 1)) % 5
    if lhs != Num[n]:
        errs += 1

nz = sum(1 for x in Den if x != 0)
print(f"=== STELLING 4: E_2(q) == (A(q^5) + 3q B(q^5)) / (A(q^5) - 3q B(q^5)) mod 5 ===")
print(f"  Gecheckt tot q^{LIM-1}: {errs} fouten ({'100% EXACT!' if errs == 0 else 'FOUT'})")
print(f"  Slechts {nz} niet-nul termen in noemer Den(q) over {LIM} graden!")
