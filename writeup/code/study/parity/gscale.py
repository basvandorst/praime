import sys, time
from math import isqrt
import gcount
from gcount import *
from hull import Stat

def G_parts(Z):
    N = isqrt(Z); R = iroot4(Z)
    o0 = Stat.ops
    part1 = sum(D(Z // (r * r)) for r in range(1, R + 1))
    o1 = Stat.ops
    part2 = 0; a = 1; steep = 0; flat = 0
    while True:
        rmax = N // a
        if rmax <= R: break
        Y = Z // a
        part2 += T(Y, R + 1, rmax) - a * (rmax - R)
        a += 1
    o2 = Stat.ops
    DN = D(N); part3 = DN - sum(N // r for r in range(1, R + 1))
    H = part1 + 2 * part2 + part3
    return (H - DN) // 2, o1 - o0, o2 - o1, Stat.ops - o2, a - 1

prev = None
for e in range(8, int(sys.argv[1]) + 1):
    Z = 10 ** e
    t = time.time(); Stat.ops = 0
    g, p1, p2, p3, na = G_parts(Z)
    tot = Stat.ops
    slope = f"{(tot/prev)**0.5 if False else 0:.3f}"
    loc = "" if prev is None else f" local exp {__import__('math').log10(tot/prev):.4f}"
    print(f"Z=10^{e}: G={g} ops={tot} part1={p1} part2={p2} part3={p3} ops/Z^(5/12)={tot/Z**(5/12):.1f} ops/sqrtZ={tot/Z**0.5:.3f}{loc} a_max={na} time {time.time()-t:.1f}s", flush=True)
    prev = tot
