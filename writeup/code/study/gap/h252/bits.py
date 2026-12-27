"""h252 / idea 29: segmented measurement of the bit-sets A_j = {n : bit j of d(n)}
and the shape-classes {v_2(d(n)) = v}, to Y = 1e7 (main) or 1e8 (held out).
Exact integer counts throughout. Memory budget: one int32 segment of SEG entries
(4*SEG bytes) plus two int32 scratch arrays of the same size -- 120 MB at SEG = 1e7.
Usage: bits.py TARGET_EXPONENT  (7 or 8)"""
import numpy as np, math, json, sys, time

K = int(sys.argv[1]); N = 10 ** K
SEG = 10 ** 7
JMAX, VMAX = 12, 10
CHECK = [10 ** 6, 10 ** 7, 10 ** 8]

B = np.zeros(JMAX, dtype=np.int64)       # |A_j| running
V = np.zeros(VMAX, dtype=np.int64)       # |{v_2(d) = v}| running
Dsum = 0                                  # sum_{n<=Y} d(n), exact
snap = {}
t0 = time.time()

lo = 1
while lo <= N:
    hi = min(lo + SEG, N + 1)            # segment [lo, hi)
    L = hi - lo
    cnt = np.zeros(L, dtype=np.int32)
    amax = math.isqrt(hi - 1)
    for a in range(1, amax + 1):
        start = max(a * a, ((lo + a - 1) // a) * a)   # first multiple of a that is >= lo and >= a^2
        if start >= hi:
            continue
        cnt[start - lo::a] += 1
    s0 = math.isqrt(lo - 1) + 1 if lo > 1 else 1
    sqs = np.array([s * s for s in range(s0, math.isqrt(hi - 1) + 1)], dtype=np.int64)
    issq = np.zeros(L, dtype=np.int32)
    if sqs.size:
        issq[sqs - lo] = 1
    d = 2 * cnt - issq                   # exact d(n) on the segment
    del cnt
    Dsum += int(d.astype(np.int64).sum())
    for j in range(JMAX):
        B[j] += int(np.count_nonzero((d >> j) & 1))
    for v in range(VMAX):
        B[0] if False else None
        V[v] += int(np.count_nonzero((d & ((1 << (v + 1)) - 1)) == (1 << v)))
    del d, issq
    for Y in CHECK:
        if Y == hi - 1:
            snap[Y] = {"D": Dsum, "B": B.tolist(), "V": V.tolist(),
                       "tower_ok": Dsum == sum((1 << j) * int(B[j]) for j in range(JMAX))}
    lo = hi

out = {"N": N, "seconds": round(time.time() - t0, 1),
       "B": B.tolist(), "V": V.tolist(), "D": Dsum,
       "tower_ok": Dsum == sum((1 << j) * int(B[j]) for j in range(JMAX)),
       "dens_A": {j: B[j] / N for j in range(JMAX)},
       "dens_V": {v: V[v] / N for v in range(VMAX)},
       "snap": snap}
print(json.dumps({k: out[k] for k in ("N", "seconds", "tower_ok", "dens_A", "dens_V")}, indent=1))
json.dump(out, open("bits_%d.json" % K, "w"), indent=1)
