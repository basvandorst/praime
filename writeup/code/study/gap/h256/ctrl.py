"""Controls: fixed-h scaling, the degenerate stretch, and the convex-difference identity."""
import math, json, random
from strip import shell, tree_perfect, tree_trapezoid, convex_difference_check

out = {}
# (a) fixed h = 100, to separate h's growth from Y's in the perfect-oracle tree
fx = []
for Y in (10**8, 10**10, 10**12):
    A, z, h = math.isqrt(Y), int(round(Y ** (1/3))), 100
    sh = shell(Y, h, z, A)
    tp = tree_perfect(Y, h, z, A, sh)
    fx.append({"Y": Y, "h": h, "S": len(sh), "perfect": tp,
               "perfect_over_SlogN": tp / (len(sh) * math.log2(A - z)),
               "trap": tree_trapezoid(Y, h, z, A)})
out["fixed_h"] = fx

# (b) the degenerate stretch: x below which L* = 2x sqrt(h/Y) < 1 (no certificate at all)
deg = []
for Y in (10**8, 10**10, 10**12, 10**13):
    h = math.ceil(math.log(Y) ** 2)
    xdeg = math.sqrt(Y) / (2 * math.sqrt(h))
    z = int(round(Y ** (1/3)))
    deg.append({"Y": Y, "h": h, "x_deg": xdeg, "z": z, "degenerate": xdeg > z,
                "frac_of_band_degenerate": max(0.0, (min(xdeg, math.isqrt(Y)) - z)) / (math.isqrt(Y) - z)})
out["degenerate"] = deg

# (c) convex difference, exact, on random boxes
random.seed(11)
for Y in (10**6, 10**8):
    h = math.ceil(math.log(Y) ** 2)
    A = math.isqrt(Y)
    boxes = []
    for _ in range(30):
        x1 = random.randint(A // 3, A - 40); x2 = x1 + random.randint(5, 35)
        y1 = max(1, Y // x2 - 3); y2 = (Y + h) // x1 + 3
        boxes.append((x1, x2, y1, y2))
    out["convex_%d" % Y] = {"boxes": len(boxes),
                            "failures": convex_difference_check(Y, h, boxes)}
print(json.dumps(out, indent=1))
