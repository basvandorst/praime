# Exact upper hull of {(x, N//x): xmin <= x <= isqrt(N)}, streaming (no point list), with per-edge statistics:
# V, B, share of steps on edges with lattice length k > K, and the deterministic edge-length bound ratio k q sqrt(N)/x^(3/2).
import sys, json, time
from math import isqrt, gcd, sqrt

def icbrt(n):
    r = round(n ** (1 / 3))
    while r ** 3 > n: r -= 1
    while (r + 1) ** 3 <= n: r += 1
    return r

def run(N):
    xmin = 2 * icbrt(2 * N) + 1; A = isqrt(N)
    hx = []; hy = []
    for x in range(xmin, A + 1):
        y = N // x
        while len(hx) >= 2:
            ox, oy = hx[-2], hy[-2]; ax, ay = hx[-1], hy[-1]
            if (ax - ox) * (y - oy) - (ay - oy) * (x - ox) <= 0:
                hx.pop(); hy.pop()
            else:
                break
        hx.append(x); hy.append(y)
    V = len(hx); B = 0; steps_gt = {10: 0, 30: 0, 100: 0}
    kmax = 0; ratio_max = 0.0; ratio_arg = None; ratio_max1 = 0.0
    hist = {}
    for i in range(V - 1):
        dx = hx[i + 1] - hx[i]; dy = hy[i] - hy[i + 1]
        k = gcd(dx, dy); q = dx // k
        B += k
        hist[k] = hist.get(k, 0) + 1
        for K in steps_gt:
            if k > K: steps_gt[K] += k
        if k >= 2:
            r2 = k * q * sqrt(N) / hx[i + 1] ** 1.5   # x = right end (where f'' is smallest)
            r1 = k * q * sqrt(N) / hx[i] ** 1.5
            if r2 > ratio_max: ratio_max = r2; ratio_arg = (hx[i], hx[i + 1], k, q)
            if r1 > ratio_max1: ratio_max1 = r1
        kmax = max(kmax, k)
    return dict(N=N, xmin=xmin, A=A, V=V, B=B, steps_per_edge=B / (V - 1), kmax=kmax,
                share_gt={K: steps_gt[K] / B for K in steps_gt},
                ratio_max_right=ratio_max, ratio_max_left=ratio_max1, ratio_arg=ratio_arg,
                hist={k: hist[k] for k in sorted(hist)[:12]})

if __name__ == '__main__':
    out = []
    for a in sys.argv[1:]:
        N = int(float(a)); t = time.time()
        r = run(N); r['sec'] = time.time() - t
        print(json.dumps(r), flush=True); out.append(r)
    json.dump(out, open('hull_out_%s.json' % sys.argv[1], 'w'))
