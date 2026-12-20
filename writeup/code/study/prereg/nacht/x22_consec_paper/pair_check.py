import sys, importlib.util
from math import gcd
spec = importlib.util.spec_from_file_location("pm", "/home/bas/tien-experimenten/nacht/x20_consecutive/src/pairmodel.py")
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)

def primes(n):
    return [p for p in range(2, n + 1) if all(p % d for d in range(2, int(p ** .5) + 1))]

def run(q, z, L):
    ps = [p for p in primes(z) if q % p]
    def S2(d):
        v = 1.0
        for p in ps:
            nu = 1 if d % p == 0 else 2
            v *= (1 - nu / p) / (1 - 1 / p) ** 2
        return v
    hmax = int(45 * L) + 10
    s0 = [0.0] + [S2(d) - 1 for d in range(1, hmax + 1)]
    phi = sum(1 for x in range(q) if gcd(x, q) == 1)
    c = q / (phi * L)
    mine = {}
    for a in [x for x in range(q) if gcd(x, q) == 1]:
        for h in range(1, hmax + 1):
            b = (a + h) % q
            if gcd(b, q) != 1:
                continue
            U = [t for t in range(1, h) if gcd(t + a, q) == 1]
            N = len(U)
            t0 = 1 + s0[h]
            t1 = sum(s0[t] + s0[h - t] for t in U)
            t2 = 0.0
            for i, x in enumerate(U):
                for y in U[i + 1:]:
                    t2 += s0[y - x]
            val = c ** 2 * (1 - c) ** N * (t0 - (c / (1 - c)) * t1 + (c / (1 - c)) ** 2 * t2)
            mine[(a, b)] = mine.get((a, b), 0.0) + val
    theirs = pm.fractions(q, z, [L])[L]
    tot_m = sum(mine.values()); tot_t = sum(theirs.values())
    worst = max(abs(mine[k] / tot_m - theirs[k] / tot_t) for k in mine)
    print(f"q={q} z={z} L={L}: max |share_mine - share_pairmodel| = {worst:.2e}; sample (1,1) share {mine[(1,1)]/tot_m:.8f} vs {theirs[(1,1)]/tot_t:.8f}")

run(3, 5, 8.0)
run(5, 13, 9.0)
run(4, 11, 9.0)
