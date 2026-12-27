"""h277: the object of sections 316/318. Exact integers only."""
import math

def piece_params(Y, x0):
    """l, D, M, W for the degree-2 piece at x0. Exact integers."""
    l = round((x0**4 / Y) ** (1/3))
    # exact check of the cut rule g*l^3 = x0  <=>  Y*l^3 = x0^4
    D = x0**3
    M = 4 * math.isqrt(l) if l > 0 else 1
    if M < 2: M = 2
    W = (D - 1) // M
    return l, D, M, W

def residues(Y, x0, l, D):
    """r_t = Y(x0^2 - x0 t + t^2) mod D, exact."""
    return [(Y * (x0*x0 - x0*t + t*t)) % D for t in range(l)]

def delta_exact(r, D, W):
    """Delta = |S+| - |S-|, exact integer count."""
    sm = sum(1 for v in r if v <= W)
    sp = sum(1 for v in r if v >= D - W)
    return sp - sm, sp, sm

def band_pieces(Y, lmin, lmax):
    """x0 in the band with l in [lmin, lmax]. Band: x0 up to isqrt(Y)."""
    out = []
    top = math.isqrt(Y)
    # l = (x0^4/Y)^(1/3) in [lmin,lmax]  =>  x0 in [(lmin^3 Y)^(1/4), (lmax^3 Y)^(1/4)]
    lo = int((lmin**3 * Y) ** 0.25)
    hi = int((lmax**3 * Y) ** 0.25) + 1
    hi = min(hi, top)
    if lo < 2: lo = 2
    n = 14
    if hi <= lo: return out
    step = max(1, (hi - lo) // n)
    for x0 in range(lo, hi + 1, step):
        l, D, M, W = piece_params(Y, x0)
        if lmin <= l <= lmax and l >= 4:
            out.append(x0)
        if len(out) >= n: break
    return out

if __name__ == "__main__":
    # sanity: reproduce section 318's identity (x0+t) r_t = Y t^3 mod x0^3
    import random
    rnd = random.Random(77731)
    bad = 0; n = 0
    for _ in range(40):
        Y = rnd.randrange(10**8, 10**9)
        x0 = rnd.randrange(1000, 10**4)
        l, D, M, W = piece_params(Y, x0)
        r = residues(Y, x0, min(l, 200), D)
        for t, v in enumerate(r):
            n += 1
            if ((x0 + t) * v - Y * t**3) % D != 0: bad += 1
    print("sec318 identity (x0+t)r_t = Y t^3 mod x0^3:", bad, "failures of", n)
