"""h229: repeat the regime (P2,P3,P4,P8) and the gap test (P7) on NON-DEGENERATE pieces.
The first run used Y = 10^k, x0 = 10^(k/2), where x0^2 | Y makes B = -Y x0 and C = Y x0^2
both divisible by q = x0^3: the linear part vanishes identically.  Here Y = 10^k + 7 and
x0 = round(Y^theta) + 1, with gcd(Y, x0) and the divisibility reported."""
import json, math
from math import isqrt, gcd

def piece(Y, theta, d=2):
    x0 = int(round(Y ** theta)) + 1
    return x0, max(int((x0 ** (d + 2) / Y) ** (1.0 / (d + 1))), 4)

def ceil_isqrt(n):
    if n <= 0: return 0
    r = isqrt(n)
    return r if r * r >= n else r + 1

def brute(A, B, C, q, N, M):
    w, out = q // M, set()
    for t in range(N):
        r = (A * t * t + B * t + C) % q
        if r < w or r > q - w: out.add(t)
    return out

def locate_u(A, B, C, q, N, M):
    D = B * B - 4 * A * C
    K, w, mod = 4 * A * q, q // M, 2 * A
    m0 = (-B) % mod
    v_hi, v_lo = C // q, (A * (N - 1) ** 2 + B * (N - 1) + C) // q
    sols, ops = set(), 0
    for u in range(v_lo - 1, v_hi + 2):
        ops += 1
        for base in (D + K * u, D + K * u + 4 * A * (q - w)):
            width = 4 * A * w
            if base + width <= 0: continue
            s_lo, s_hi = ceil_isqrt(base), isqrt(base + width)
            if s_hi < s_lo: continue
            sp = s_lo + ((m0 - s_lo) % mod)
            while sp <= s_hi:
                t, rem = divmod(-B - sp, mod)
                if rem == 0 and 0 <= t < N:
                    r = (A * t * t + B * t + C) % q
                    if r < w or r > q - w: sols.add(t)
                sp += mod
    return sols, ops

def gapcount(vals, q):
    v = sorted(set(vals))
    g = {v[i + 1] - v[i] for i in range(len(v) - 1)}
    g.add(q - v[-1] + v[0])
    return len(g)

rows, icases, ifail = [], 0, 0
for k, th in [(8, 0.42), (8, 0.5), (10, 0.42), (10, 0.5), (12, 0.5), (14, 0.5)]:
    Y = 10 ** k + 7
    x0, ell = piece(Y, th)
    A, B, C, q = Y, -Y * x0, Y * x0 * x0, x0 ** 3
    N, M = ell, max(isqrt(ell), 2)
    D = B * B - 4 * A * C
    for t in range(0, N, max(1, N // 400)):
        s = 2 * A * t + B; icases += 1
        ifail += ((s*s - D) % (4*A*q) != (4*A*((A*t*t + B*t + C) % q)) % (4*A*q))
    ref = brute(A, B, C, q, N, M)
    got, ops = locate_u(A, B, C, q, N, M)
    lin = [(B * t + C) % q for t in range(N)]
    quad = [(A * t * t + B * t + C) % q for t in range(N)]
    g1, g2 = gapcount(lin, q), gapcount(quad, q)
    U_pred = Y * ell / x0 ** 2
    rows.append(dict(Y=Y, theta=th, x0=x0, ell=ell, M=M, U_ops=ops,
                     U_over_pred=ops / U_pred, U_over_ell=ops / ell, YoverX2=Y / x0**2,
                     n_true=len(ref), misses=len(ref - got), false_pos=len(got - ref),
                     density=len(ref) / ops, period_fraction=ell / q,
                     gaps_linear=g1, gaps_quadratic=g2, gaps_quad_over_N=g2 / N,
                     B_mod_q=int(B % q != 0), gcd_Y_x0=gcd(Y, x0)))
    r = rows[-1]
    print(f"Y=1e{k}+7 th={th}: x0={x0} ell={ell} M={M} | U/ell={r['U_over_ell']:.2f} "
          f"(Y/x0^2={r['YoverX2']:.2f}) U/pred={r['U_over_pred']:.3f} | true={len(ref)} "
          f"miss={r['misses']} fp={r['false_pos']} | gaps lin={g1} quad={g2} "
          f"(quad/N={g2/N:.3f}) | ell/q={r['period_fraction']:.2e}", flush=True)

Y = 10**14 + 7; x0, ell = piece(Y, 0.5)
A, B, C, q = Y, -Y * x0, Y * x0 * x0, x0 ** 3
xs, ys = [], []
n = 64
while n <= ell:
    g = gapcount([(A*t*t + B*t + C) % q for t in range(n)], q)
    xs.append(math.log(n)); ys.append(math.log(g))
    print(f"  N={n:6d} -> quad gaps={g:6d}  /N={g/n:.3f}", flush=True)
    n *= 2
kk = len(xs); mx = sum(xs)/kk; my = sum(ys)/kk
slope = sum((a-mx)*(b-my) for a,b in zip(xs,ys)) / sum((a-mx)**2 for a in xs)
print(f"\nP7 slope d log(#gaps)/d log N = {slope:.4f}  (three-distance => 0)")
print(f"P8 identity: {icases} cases, {ifail} failures")
json.dump(dict(rows=rows, growth_slope=slope, identity_cases=icases,
               identity_failures=ifail), open("nondegen.json", "w"), indent=1)
