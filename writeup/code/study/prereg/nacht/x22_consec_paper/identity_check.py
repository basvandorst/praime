from itertools import combinations
from math import gcd, prod

q, a, L = 3, 1, 8.0
small = [2, 3, 5]
P = prod(small)
dens = prod(1 - 1 / p for p in small)
rho = 1 / (L * dens)
c = q / ((q - 1) * L)
tail_primes = [p for p in small if q % p]


def survivor(n):
    return all(n % p for p in small)


def S(H):
    v = 1.0
    for p in tail_primes:
        v *= (1 - len({h % p for h in H}) / p) * (1 - 1 / p) ** (-len(H))
    return v


def S0(H):
    H = tuple(H)
    return sum((-1) ** (len(H) - k) * S(T) for k in range(len(H) + 1) for T in combinations(H, k))


def model(h):
    period = P * q // gcd(P, q)
    vals = []
    for n in range(period):
        if n % q != a:
            continue
        if not (survivor(n) and survivor(n + h)):
            vals.append(0.0)
            continue
        between = sum(1 for t in range(1, h) if survivor(n + t))
        vals.append(rho * rho * (1 - rho) ** between)
    return sum(vals) / len(vals)


def los_all_orders(h):
    U = [t for t in range(1, h) if gcd(t + a, q) == 1]
    total = 0.0
    for A in ((), (0,), (h,), (0, h)):
        for k in range(len(U) + 1):
            for T in combinations(U, k):
                total += c ** (2 + k) * (1 - c) ** (len(U) - k) * (-1) ** k * S0(A + T)
    return total


def los_pair_truncated(h):
    U = [t for t in range(1, h) if gcd(t + a, q) == 1]
    total = 0.0
    for A in ((), (0,), (h,), (0, h)):
        for k in range(len(U) + 1):
            if len(A) + k not in (0, 2):
                continue
            for T in combinations(U, k):
                total += c ** (2 + k) * (1 - c) ** (len(U) - k) * (-1) ** k * S0(A + T)
    return total


print(f"q={q} a={a} z=5 L={L} rho={rho:.6f} c={c:.6f} (model conditional density {rho * prod(1 - 1 / p for p in tail_primes):.6f})")
worst = 0.0
for h in range(1, 20):
    if gcd(a + h, q) != 1:
        continue
    m, f, t = model(h), los_all_orders(h), los_pair_truncated(h)
    worst = max(worst, abs(m - f))
    print(f"h={h:2d} model={m:.12f} LOS_all_orders={f:.12f} diff={m - f:+.1e} LOS_pair_truncated={t:.12f}")
print(f"max |model - LOS all orders| = {worst:.1e}")
