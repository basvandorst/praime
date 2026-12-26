#!/usr/bin/env python3
# Referee check of Lemma 2_W (h158): for lines l(t) near the hyperbola Y/t, the set {t in (z,A]: |Y/t - l(t)| <= W}
# consists of at most two intervals, each of length <= 8 sqrt(W) a^(3/2)/sqrt(Y) (a = left end).
# Lines: tangents at random a0 with random vertical offsets in [-W, W] and random slope perturbations.
import random, json, math
random.seed(160)
out = []
for Y in (10**8, 10**10):
    A = int(math.isqrt(Y)); z = int(round(Y ** (1/3)))
    for W in (1, 2, 7, 16, 56, 200):
        assert Y > 4096 * W * W or W >= 56, (Y, W)
        worst = 0.0; maxint = 0
        for trial in range(400):
            a0 = math.exp(random.uniform(math.log(z + 1), math.log(A)))
            slope = -Y / a0**2 * (1 + random.uniform(-0.5, 0.5) * random.choice([0, 1e-3, 1e-1, 1]))
            off = random.uniform(-W, W)
            # l(t) = Y/a0 + off + slope (t - a0); phi(t) = Y/t - l(t)
            # find the set {|phi| <= W} on (z, A] by solving phi = +-W: multiply by t -> quadratics
            # phi(t) = Y/t - c - slope t, c = Y/a0 + off - slope a0
            c = Y / a0 + off - slope * a0
            ends = []
            for s in (W, -W):
                # Y/t - c - slope t = s  ->  -slope t^2 - (c + s) t + Y = 0
                qa, qb, qc = -slope, -(c + s), Y
                disc = qb * qb - 4 * qa * qc
                if disc >= 0:
                    r = math.sqrt(disc)
                    ends += [(-qb - r) / (2 * qa), (-qb + r) / (2 * qa)]
            pts = sorted(set([z + 1e-9, A] + [e for e in ends if z < e < A]))
            # test midpoints of consecutive candidate points
            intervals = []
            cur = None
            for i in range(len(pts) - 1):
                mid = 0.5 * (pts[i] + pts[i + 1])
                phi = Y / mid - c - slope * mid
                inside = abs(phi) <= W
                if inside:
                    if cur is None: cur = [pts[i], pts[i + 1]]
                    else: cur[1] = pts[i + 1]
                else:
                    if cur is not None: intervals.append(cur); cur = None
            if cur is not None: intervals.append(cur)
            maxint = max(maxint, len(intervals))
            for a, b in intervals:
                bound = 8 * math.sqrt(W) * a ** 1.5 / math.sqrt(Y)
                worst = max(worst, (b - a) / bound)
        out.append({'Y': Y, 'W': W, 'max_intervals': maxint, 'max_length_over_bound': worst})
        print(out[-1])
json.dump(out, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH160/lemma2W_ref.json', 'w'), indent=1)
