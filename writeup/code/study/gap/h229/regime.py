"""h229: parameter regime of a real ladder piece, the completed-square identity (P8),
attack (a) = enumerate u, one integer square root + one AP step each (P2, P3, P4), and the
period fraction that excludes the class-number route (P5).  Exact integer arithmetic."""
import json, math
from math import isqrt

def piece(Y, theta, d=2):
    x0 = int(round(Y ** theta))
    ell = int((x0 ** (d + 2) / Y) ** (1.0 / (d + 1)))
    return x0, max(ell, 4)

def coeffs2(Y, x0):
    return Y, -Y * x0, Y * x0 * x0, x0 ** 3          # A, B, C, q  (P = (At^2+Bt+C)/q)

def brute(A, B, C, q, N, M):
    w, out = q // M, set()
    for t in range(N):
        r = (A * t * t + B * t + C) % q
        if r < w or r > q - w:
            out.add(t)
    return out

def ceil_isqrt(n):
    if n <= 0: return 0
    r = isqrt(n)
    return r if r * r >= n else r + 1

def locate_u(A, B, C, q, N, M):
    """Enumerate u = (At^2+Bt+C) div q.  s' = -s = -B-2At, s' == m0 (mod 2A).
    s'^2 - (-D) ... : s^2 - D = 4A(At^2+Bt+C) exactly, so s'^2 = D + 4A(qu + r).
    Complete by construction.  Cost = one isqrt + one AP step per u."""
    D = B * B - 4 * A * C
    K, w, mod = 4 * A * q, q // M, 2 * A
    m0 = (-B) % mod
    v_hi = (A * 0 + B * 0 + C) // q
    v_lo = (A * (N - 1) ** 2 + B * (N - 1) + C) // q
    sols, ops = set(), 0
    for u in range(v_lo - 1, v_hi + 2):
        ops += 1
        for base, width in ((D + K * u, 4 * A * w),
                            (D + K * u + 4 * A * (q - w), 4 * A * w)):
            if base + width <= 0:
                continue
            s_lo, s_hi = ceil_isqrt(base), isqrt(base + width)
            if s_hi < s_lo:
                continue
            sp = s_lo + ((m0 - s_lo) % mod)
            while sp <= s_hi:
                t, rem = divmod(-B - sp, mod)
                if rem == 0 and 0 <= t < N:
                    r = (A * t * t + B * t + C) % q
                    if r < w or r > q - w:
                        sols.add(t)
                sp += mod
    return sols, ops

SCALES = [(10**8, 0.42), (10**8, 0.5), (10**10, 0.42), (10**10, 0.5),
          (10**12, 0.5), (10**14, 0.5)]
rows, ident_cases, ident_fail = [], 0, 0
for Y, th in SCALES:
    x0, ell = piece(Y, th)
    A, B, C, q = coeffs2(Y, x0)
    N, M, D = ell, max(isqrt(ell), 2), None
    D = B * B - 4 * A * C
    for t in range(0, N, max(1, N // 400)):
        s = 2 * A * t + B
        ident_cases += 1
        ident_fail += ((s * s - D) % (4 * A * q)
                       != (4 * A * ((A * t * t + B * t + C) % q)) % (4 * A * q))
    ref = brute(A, B, C, q, N, M)
    got, ops = locate_u(A, B, C, q, N, M)
    U_pred = Y * ell / x0 ** 2
    rows.append(dict(Y=Y, theta=th, x0=x0, ell=ell, M=M,
                     U_ops=ops, U_pred=U_pred, U_over_pred=ops / U_pred,
                     U_over_ell=ops / ell, YoverX2=Y / x0 ** 2,
                     n_true=len(ref), n_found=len(got),
                     misses=len(ref - got), false_pos=len(got - ref),
                     density=len(ref) / ops, period_fraction=ell / q))
    r = rows[-1]
    print(f"Y=1e{round(math.log10(Y))} th={th}: x0={x0} ell={ell} M={M} | "
          f"U={ops} pred={U_pred:.0f} U/pred={r['U_over_pred']:.3f} U/ell={r['U_over_ell']:.2f} "
          f"(Y/x0^2={r['YoverX2']:.2f}) | true={len(ref)} found={len(got)} "
          f"miss={r['misses']} fp={r['false_pos']} | dens={r['density']:.4f} "
          f"ell/q={r['period_fraction']:.3e}", flush=True)
print(f"\nP8 identity: {ident_cases} cases, {ident_fail} failures")
json.dump(dict(rows=rows, identity_cases=ident_cases, identity_failures=ident_fail),
          open("regime.json", "w"), indent=1)
