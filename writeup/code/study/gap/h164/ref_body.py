# Referee h159: (1) random symmetric convex bodies of area < 4: count primitive pairs (Lemma 2 input);
# (2) the range formula eta(k,l) = (1-k-l)/(3(1-k+l)) and delta'.
import numpy as np, json, math
from math import gcd
rng = np.random.default_rng(3)
def hull(P):
    P = sorted(set(map(tuple, P)))
    def cross(o, a, b): return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
    lo = []
    for p in P:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0: lo.pop()
        lo.append(p)
    up = []
    for p in reversed(P):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0: up.pop()
        up.append(p)
    return lo[:-1] + up[:-1]
def area(H):
    return abs(sum(H[i][0]*H[(i+1) % len(H)][1] - H[(i+1) % len(H)][0]*H[i][1] for i in range(len(H)))) / 2
def inside(H, q):
    n = len(H)
    s = 0
    for i in range(n):
        a, b = H[i], H[(i+1) % n]
        c = (b[0]-a[0])*(q[1]-a[1]) - (b[1]-a[1])*(q[0]-a[0])
        if c < 0: s |= 1
        if c > 0: s |= 2
    return s != 3
worst = 0; worst_area = None; trials = 0; viol = 0
for _ in range(20000):
    m = rng.integers(2, 6)
    pts = rng.normal(size=(m, 2)) * rng.uniform(0.3, 3.0, size=(1, 2))
    th = rng.uniform(0, math.pi); R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    pts = pts @ R.T
    P = np.vstack([pts, -pts])
    H = hull(P.tolist())
    if len(H) < 3: continue
    A = area(H)
    if A >= 4: continue
    trials += 1
    # primitive lattice points strictly inside (k>=1 or (k==0,n>=1)) ; interior test: use hull of open body ~ closed hull here, count points not on boundary
    rad = int(np.abs(P).max()) + 1
    cnt = 0
    for k in range(0, rad + 1):
        for n in range(-rad, rad + 1):
            if k == 0 and n <= 0: continue
            if gcd(k, abs(n)) != 1: continue
            if inside(H, (k, n)):
                # exclude boundary points: strict test
                strict = True
                nH = len(H)
                for i in range(nH):
                    a, b = H[i], H[(i+1) % nH]
                    if (b[0]-a[0])*(n-a[1]) - (b[1]-a[1])*(k-a[0]) == 0: strict = False
                if strict: cnt += 1
    if cnt > worst: worst, worst_area = cnt, A
    if cnt > 3: viol += 1
res = dict(trials_area_below_4=trials, max_primitive_pairs=worst, area_at_max=worst_area, violations=viol)
# range formula
def eta(k, l): return (1 - k - l) / (3 * (1 - k + l))
res['eta'] = {'vdC(1/6,2/3)': eta(1/6, 2/3), 'Bourgain(13/84,55/84)': eta(13/84, 55/84), 'Huxley(32/205,269/410)': eta(32/205, 269/410), 'conj(0,1/2)': eta(0, 0.5)}
res['delta_prime_eta0'] = (1/18) * (2/5)
print(json.dumps(res, indent=1))
json.dump(res, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH164/ref_body.json', 'w'), indent=1)
