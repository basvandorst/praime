"""Own hull measurement: vertex count of conv(Z^2 cap disc of radius r) by Andrew's monotone chain on the
column extremes (top and bottom), full hull, no formula shortcut. Integer radii r = R..R+M-1 and M random
real radii r = sqrt(S)/4 with S uniform in [16 R^2, 16 (R+M0)^2)."""
import sys, math, random, json, time
from math import isqrt

def cross(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])

def hull_vertices(S):
    # points 16(x^2+y^2) <= S ; extremes per column
    xmax = isqrt(S) // 4
    top = []; bot = []
    for x in range(-xmax, xmax + 1):
        y = isqrt(S - 16 * x * x) // 4
        top.append((x, y)); bot.append((x, -y))
    # lower hull over bot (x increasing), upper hull over top (x decreasing)
    lower = []
    for p in bot:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0: lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(top):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0: upper.pop()
        upper.append(p)
    return len(lower) + len(upper) - 2

def stats(v):
    m = sum(v) / len(v); sd = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))
    return dict(n=len(v), mean=m, sd=sd, se=sd / math.sqrt(len(v)))

if __name__ == '__main__':
    R = int(sys.argv[1]); M = int(sys.argv[2]); M0 = int(sys.argv[3]) if len(sys.argv) > 3 else M
    t0 = time.time()
    vi = [hull_vertices(16 * r * r) / r ** (2 / 3) for r in range(R, R + M)]
    rng = random.Random(95)
    vr = []
    for _ in range(M):
        S = rng.randrange(16 * R * R, 16 * (R + M0) ** 2); r = math.sqrt(S) / 4
        vr.append(hull_vertices(S) / r ** (2 / 3))
    si, sr = stats(vi), stats(vr)
    out = dict(R=R, M=M, int=si, rnd=sr, delta=si['mean'] - sr['mean'],
               delta_se=math.sqrt(si['se'] ** 2 + sr['se'] ** 2), seconds=time.time() - t0)
    print(json.dumps(out, indent=1))
    json.dump(out, open('hull95_%d_%d.json' % (R, M), 'w'), indent=1)
