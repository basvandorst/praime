import math
import sys
from lfun import characters, conductor, primitive_data, factor

QMAX = 60
U0 = 6 * math.log(10)


def li(x):
    return li_series(math.log(x))


def li_series(L):
    s, term = 0.0, 1.0
    for k in range(1, 200):
        term *= L / k
        s += term / k
        if term / k < 1e-17 * abs(s):
            break
    return 0.5772156649015329 + math.log(L) + s


def checkpoints(kmax):
    return [round(10 ** (6 + k / 100)) for k in range(kmax + 1)]


def model_zeros(q, T):
    out = []
    n = 1
    while True:
        target = n - 0.5
        lo, hi = 1e-6, 2000.0
        f = lambda t: t / (2 * math.pi) * math.log(q * t / (2 * math.pi * math.e))
        if f(hi) < target:
            break
        tmin = 2 * math.pi / q
        lo = tmin
        for _ in range(80):
            mid = (lo + hi) / 2
            if f(mid) < target:
                lo = mid
            else:
                hi = mid
        if hi > T:
            break
        out.append(hi)
        n += 1
    return out


def char_noise(q, real, lam):
    zs = model_zeros(q, 100.0)
    gam = zs + [-z for z in zs]
    w = [1 / (0.25 + g * g) for g in gam]
    off = 0.0
    for i in range(len(gam)):
        for j in range(i + 1, len(gam)):
            om = abs(gam[i] - gam[j])
            a2 = min(1.0, 2 / (om * lam) ** 2)
            off += 2 * w[i] * w[j] * a2
    cross = 0.0
    if real:
        for i, g in enumerate(gam):
            if g > 0:
                cross += 4 * 2 * w[i] * min(1.0, 2 / (g * lam) ** 2)
    return off + cross


def match_primitive(row, d, prims):
    q = conductor(row, d)
    for p in prims:
        if p['q'] != q:
            continue
        if all(abs(row[n] - p['row'][n % q]) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
            return p
    raise RuntimeError("no primitive match")


def main():
    prims = primitive_data(QMAX)
    runs = [(int(a), "K=" + a) for a in sys.argv[1:]] or [(400, "1e10"), (500, "1e11")]
    for kmax, tag in runs:
        xs = checkpoints(kmax)
        Ls = [math.log(x) for x in xs]
        inv_L = sum(1 / L for L in Ls) / len(Ls)
        inv_L2 = sum(1 / L ** 2 for L in Ls) / len(Ls)
        c2 = sum((L * li(math.sqrt(x)) / (2 * math.sqrt(x))) ** 2 for x, L in zip(xs, Ls)) / len(Ls)
        lam = Ls[-1] - Ls[0]
        noise_cache = {}
        print(f"# window 1e6..{tag}: checkpoints {len(xs)}, Lambda {lam:.4f}, <1/L> {inv_L:.6f}, <1/L^2> {inv_L2:.6f}, <c(x)^2> {c2:.6f}")
        print("# d phi nreal D_psi D_theta P_pi sigma sys tol_pi tol_psi D_naive")
        for d in range(3, QMAX + 1):
            phi = sum(1 for n in range(1, d + 1) if math.gcd(n, d) == 1)
            Ssum = Wsum = Nsum = 0.0
            nreal = 0
            var = 0.0
            for row in characters(d):
                if all(abs(row[n] - 1) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
                    continue
                p = match_primitive(row, d, prims)
                Ssum += p['S']
                Nsum += p['S'] - 2 * p['r1']
                Wsum += p['W']
                key = (p['q'], p['real'])
                if key not in noise_cache:
                    noise_cache[key] = char_noise(p['q'], p['real'], lam)
                if p['real']:
                    nreal += 1
                    var += noise_cache[key]
                else:
                    var += 2 * noise_cache[key]
            D_psi = Ssum / phi
            D_theta = (Ssum + nreal) / phi
            P_pi = (Ssum + Wsum * inv_L + nreal * c2) / phi
            sigma = math.sqrt(var) / phi
            sys_ = 5 * Wsum * inv_L2 / phi
            print(f"{d} {phi} {nreal} {D_psi:.6f} {D_theta:.6f} {P_pi:.6f} {sigma:.6f} {sys_:.6f} {3 * sigma + sys_:.6f} {3 * sigma:.6f} {Nsum / phi:.6f}")


if __name__ == "__main__":
    main()
