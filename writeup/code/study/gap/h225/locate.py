"""h225 (2): sub-piece location. On a sub-piece of length ell' the quadratic part of a
ladder piece moves by A ell'^2; choose ell' = (A M)^(-1/2) so that is <= 1/M, and the
sub-problem is linear, where the near-integer points come from the three-distance structure
of the slope's continued fraction in polylog + O(output).
Exact integers throughout: P(t) = (a2 t^2 + a1 t + a0)/q, q = x0^3."""
import json, math
from fractions import Fraction

OPS = {'cf':0, 'greedy':0, 'walk':0, 'subpieces':0, 'emitted':0}

def signed(v, q):
    v %= q
    return v - q if v > q//2 else v

def convergents(alpha, q):
    """denominators Q_i with signed remainders r_i = signed(alpha*Q_i, q), |r_i| decreasing."""
    res = []
    p0, q0, p1, q1 = 0, 1, 1, 0
    a, b = alpha % q, q
    # continued fraction of alpha/q
    while b:
        c = a // b
        a, b = b, a - c*b
        p0, p1 = p1, p0 + c*p1
        q0, q1 = q1, q0 + c*q1
        OPS['cf'] += 1
        Q = p1          # denominator of the convergent of alpha/q is p1 here (see check below)
        if Q > 0:
            res.append((Q, signed(alpha*Q, q)))
        if Q > q: break
    # keep only records in |r|
    out = []; best = None
    for Q, r in sorted(res):
        if best is None or abs(r) < best:
            out.append((Q, r)); best = abs(r)
    return out

def near_lin(alpha, beta, q, E, N):
    """all u in [0,N) with |signed(alpha*u+beta)| <= E.  Returns sorted list."""
    if N <= 0: return []
    alpha %= q
    if alpha == 0:
        return list(range(N)) if abs(signed(beta,q)) <= E else []
    conv = convergents(alpha, q)
    # --- greedy descent to some solution ---
    u, v = 0, signed(beta, q)
    for Q, r in reversed(conv):                       # |r| decreasing -> iterate large |r| first
        while abs(v) > E and u + Q < N and ((r > 0) != (v > 0)) and abs(v + r) < abs(v):
            u += Q; v = signed(v + r, q); OPS['greedy'] += 1
    sols = []
    if abs(v) <= E and u < N:
        # --- three-distance walk: consecutive solutions differ by a return step ---
        steps = sorted({Q for Q, r in conv if abs(r) <= 2*E})
        if steps:
            k = steps[0]
            cands = sorted({k} | {Q for Q in steps[:2]} | {sum(steps[:2])})
        else:
            cands = [1]
        # walk left to the first solution
        cur = u
        while True:
            nxt = None
            for s in cands:
                t = cur - s
                if t >= 0 and abs(signed(alpha*t + beta, q)) <= E:
                    OPS['walk'] += 1
                    nxt = t if nxt is None else max(nxt, t)
            OPS['walk'] += len(cands)
            if nxt is None: break
            cur = nxt
        # walk right collecting everything
        while cur < N:
            sols.append(cur); OPS['emitted'] += 1
            nxt = None
            for s in cands:
                t = cur + s
                if t < N and abs(signed(alpha*t + beta, q)) <= E:
                    nxt = t if nxt is None else min(nxt, t)
            OPS['walk'] += len(cands)
            if nxt is None: break
            cur = nxt
    return sols

def locate_piece(Y, x0, N, M, count_ops=True):
    """all t in [0,N) with ||P(t)|| < 1/M for the degree-2 Taylor of Y/x at x0."""
    q = x0**3
    a2, a1, a0 = Y, -Y*x0, Y*x0*x0            # P(t) = (a2 t^2 + a1 t + a0)/q
    A = Fraction(a2, q)
    # sub-piece length: A*ell'^2 <= 1/M
    lp = max(1, int(math.isqrt(int(q // (a2 * M))) if a2*M <= q else 1))
    out = []
    t0 = 0
    while t0 < N:
        L = min(lp, N - t0)
        OPS['subpieces'] += 1
        drift_num = a2 * L * L                 # A*L^2 = drift_num/q
        # tolerance: 1/M + drift  (superset), in units of q
        E = q // M + drift_num + 1
        alpha = 2*a2*t0 + a1
        beta  = a2*t0*t0 + a1*t0 + a0
        for u in near_lin(alpha, beta, q, E, L):
            out.append(t0 + u)
        t0 += L
    return sorted(set(out)), lp

def brute(Y, x0, N, M):
    q = x0**3; a2, a1, a0 = Y, -Y*x0, Y*x0*x0
    thr = q // M
    return [t for t in range(N) if abs(signed(a2*t*t + a1*t + a0, q)) <= thr]

if __name__ == '__main__':
    import sys
    res = []
    cases = []
    for Y in (10**8, 10**10, 10**12):
        for frac in (0.5, 0.7, 1.0):           # x0 = frac * sqrt(Y) (top of the band)
            x0 = int(frac*math.isqrt(Y))
            N = max(8, int((x0**4/Y)**(1/3)))
            M = max(2, int(4*math.sqrt(N)))
            cases.append((Y, x0, N, M))
    print(f"{'Y':>8} {'x0':>10} {'N':>7} {'M':>6} {'ellp':>7} {'|true|':>7} {'|found|':>8} {'miss':>5} {'ops':>9}")
    for (Y, x0, N, M) in cases:
        for k in OPS: OPS[k] = 0
        found, lp = locate_piece(Y, x0, N, M)
        tr = brute(Y, x0, N, M)
        miss = [t for t in tr if t not in set(found)]
        ops = OPS['cf']+OPS['greedy']+OPS['walk']+OPS['subpieces']
        res.append(dict(Y=Y, x0=x0, N=N, M=M, ellp=lp, true=len(tr), found=len(found),
                        miss=len(miss), ops=ops, ops_detail=dict(OPS),
                        ratio_ops_N=ops/N, ratio_ops_sqrtN=ops/math.sqrt(N)))
        print(f"{Y:>8.0e} {x0:>10} {N:>7} {M:>6} {lp:>7} {len(tr):>7} {len(found):>8} {len(miss):>5} {ops:>9}")
    json.dump(res, open('locate.json','w'), indent=1)
    print("\nwrote locate.json")
