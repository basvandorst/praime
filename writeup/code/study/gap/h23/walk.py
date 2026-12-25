"""Hull walk on the hyperbola b = Y/a over a band, recording every edge (vertices) so that
edge statistics against the shell rows can be measured.  Same algorithm as hull.py but it
returns the list of hull vertices (a, b) visited, left to right order reversed (walk is leftwards)."""
from hull import Stat

def hull_edges(x_lo, x_hi, Y):
    fl = lambda x: Y // x
    inC = lambda a, b: a * b > Y             # outside point
    steeper = lambda x, dx, dy: Y * dx > dy * x * x
    x = x_hi; y = fl(x) + 1
    verts = [(x, y)]
    lo = (1, 0); stack = [(0, 1)]
    while x > x_lo:
        Stat.ops += 1
        if inC(x - 1, y):
            x -= 1; verts.append((x, y)); continue       # flat edge (dx=1, dy=0)
        while not inC(x - stack[-1][0], y + stack[-1][1]):
            lo = stack.pop(); Stat.ops += 1
        while True:
            Stat.ops += 1
            hi = stack[-1]
            m = (lo[0] + hi[0], lo[1] + hi[1])
            if x - m[0] < x_lo: break
            if inC(x - m[0], y + m[1]):
                stack.append(m)
            else:
                if steeper(x - m[0], m[0], m[1]): break
                def ok(k):
                    d = (lo[0] + k * hi[0], lo[1] + k * hi[1])
                    if x - d[0] < x_lo: return False
                    return (not inC(x - d[0], y + d[1])) and (not steeper(x - d[0], d[0], d[1]))
                k = 1
                while ok(2 * k): k *= 2; Stat.ops += 1
                a, b = k, 2 * k
                while b - a > 1:
                    mid = (a + b) // 2
                    if ok(mid): a = mid
                    else: b = mid
                    Stat.ops += 1
                lo = (lo[0] + a * hi[0], lo[1] + a * hi[1])
        hi = stack[-1]
        if hi[0] == 0 or x - hi[0] < x_lo: break
        dx, dy = hi
        x -= dx; y += dy; verts.append((x, y))
    return verts, x      # x = first column not covered (direct columns x_lo..x)
