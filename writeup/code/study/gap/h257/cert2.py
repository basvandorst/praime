#!/usr/bin/env python3
"""POST-HOC (run after the held-out scale, not registered): does a DEGREE-2
certificate batch across cells?  Exact integers.

  Y/(x0+t) = Y/x0 - (Y/x0^2)t + (Y/x0^3)t^2 + err,  -E2 <= err <= 0,
  E2 = Y*T^3/(x0^3*(x0+T)).   {L2(t)} = (Y*(x0^2 - x0 t + t^2)) mod x0^3 / x0^3.
"""
import math, sys, json
from mine import cells, shell_mask

def certify2(Y, x0, T, h):
    Q = x0 ** 3
    W = x0 + T
    lowfence = Y * T ** 3                       # Q*E2*W
    highfence = Q * W - h * x0 * x0 * W         # Q*W*(1 - delta), delta = h/x0
    for t in range(T):
        f = (Y * (x0 * x0 - x0 * t + t * t)) % Q
        fw = f * W
        if fw >= highfence or fw < lowfence:
            return False
    return True

for e in [int(a) for a in sys.argv[1:]] or [8, 10]:
    Y = 10 ** e
    A = math.isqrt(Y); z = math.ceil(Y ** (1 / 3))
    while z ** 3 < Y: z += 1
    h = math.ceil(math.log(Y))
    cs = cells(Y, z, A)
    _, mask = shell_mask(Y, z + 1, A, h); off = z + 1
    print("Y=1e%d  (Y^(1/12) = %.1f cells is the derived degree-2 reach)" % (e, Y ** (1 / 12)))
    for B in (1, 2, 4, 8, 16, 32):
        emp = cert = fp = 0
        for i in range(0, len(cs) - B + 1, B):
            x0 = cs[i][0]; T = cs[i + B - 1][0] + cs[i + B - 1][1] - x0
            if x0 + T - 1 > A: continue
            isempty = not bool(mask[x0 - off: x0 - off + T].any())
            ok = certify2(Y, x0, T, h)
            if isempty:
                emp += 1
                if ok: cert += 1
            elif ok: fp += 1
        print("   deg-2 B=%-3d empty=%-7d certified=%-7d (%.4f)  false_pos=%d"
              % (B, emp, cert, cert / emp if emp else 0, fp))
