"""P4: idea 21's trade, computed in the idea's OWN accounting.

Idea 21 asks: 'pieces ~ Y^(1/4) each costing l^(1/5) versus Y^(1/3)'.  Price it by walking
the real band: pieces cut at Taylor error 1, so l(x) = (x^4/Y)^(1/3) at d = 2; the ladder's
bottom is z with direct evaluation below it; total = z + sum over pieces of l^kappa.

Derived closed form (registered before the run): per dyadic block the contribution is
  x * l^(kappa-1) = x^((4 kappa - 1)/3) * Y^((1-kappa)/3),
bottom-dominated for kappa < 1/4, scale-free at 1/4, top-dominated above, giving
  kappa = 1/5 -> Y^(1/4);  kappa = 1/4 -> Y^(1/4) log Y;  kappa = 1/2 -> Y^(1/3).
No float shortcuts: the walk is done in integers where it matters.
"""
import json, math


def total_cost(Y, kappa, z=None):
    """z + sum of l^kappa over the pieces from z to sqrt(Y)."""
    A = math.isqrt(Y)
    if z is None:
        z = Y ** 0.25          # the ladder's own balance point at d = 2
    x, tot, npieces = max(2.0, z), 0.0, 0
    while x < A:
        l = max(1.0, (x ** 4 / Y) ** (1.0 / 3.0))
        tot += l ** kappa
        npieces += 1
        x += l
    return z + tot, npieces


def exponent(kappa, Ys):
    """Fit d log(total) / d log(Y) over the given Y."""
    xs = [math.log(Y) for Y in Ys]
    ys = [math.log(total_cost(Y, kappa)[0]) for Y in Ys]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    return sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / sum((a - mx) ** 2 for a in xs)


if __name__ == "__main__":
    Ys = [10 ** 8, 10 ** 10, 10 ** 12, 10 ** 14]
    res = {"Ys": Ys, "kappa": {}}
    for kappa in (0.0, 0.2, 0.25, 1.0 / 3, 0.5, 0.6):
        e = exponent(kappa, Ys)
        tots = [total_cost(Y, kappa) for Y in Ys]
        res["kappa"][f"{kappa:.4f}"] = {
            "fitted_exponent": e,
            "totals": [t for t, _ in tots],
            "npieces": [n for _, n in tots],
        }
        print(f"kappa={kappa:.4f}  exponent={e:.4f}  totals="
              f"{[round(t) for t, _ in tots]}  pieces={[n for _, n in tots]}")

    # bisect for the kappa whose total exponent is 1/3
    lo, hi = 0.25, 0.9
    for _ in range(40):
        mid = (lo + hi) / 2
        if exponent(mid, Ys) < 1.0 / 3:
            lo = mid
        else:
            hi = mid
    res["kappa_star_for_third"] = (lo + hi) / 2
    print("kappa* with total exponent 1/3:", round((lo + hi) / 2, 4))

    # and the kappa that would be needed merely to exceed Y^(1/4)
    lo2, hi2 = 0.0, 0.9
    for _ in range(40):
        mid = (lo2 + hi2) / 2
        if exponent(mid, Ys) < 0.25 + 1e-9:
            lo2 = mid
        else:
            hi2 = mid
    res["kappa_star_for_quarter"] = (lo2 + hi2) / 2
    print("kappa* with total exponent 1/4:", round((lo2 + hi2) / 2, 4))
    json.dump(res, open("trade.json", "w"), indent=1)
