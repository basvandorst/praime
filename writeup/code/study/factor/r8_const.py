"""Independent pin-down of the optimal-cover constant and the m*, r* scaling.
Continuous relaxation of Harvey's model (q in [sqrt N, 2 sqrt N]); greedy min-cost cover.
Reports constant = optimal_cost / N^(1/5), and best m / N^(1/5)."""
import math, heapq
from math import gcd
import numpy as np

def candidates(N, m, Amax):
    sN = math.sqrt(N); Q0, Q1 = sN, 2 * sN; L, H, C = [], [], []
    for a in range(1, Amax + 1):
        for b in range(max(1, int(a * 0.8)), int(a * 4.4) + 2):
            if gcd(a, b) != 1: continue
            k = a * b; rk = math.sqrt(k * N); x0 = 2 * rk
            need = max(a * Q0 + b * N / Q0, a * Q1 + b * N / Q1) - x0
            J = max(1, int(math.ceil(need / m)))
            J = min(J, 400)
            for j in range(1, J + 1):
                w = j * m; c = (x0 + w) / (2 * a); hw = math.sqrt(4 * rk * w + w * w) / (2 * a)
                if hw * 2 < 0: continue
                lo, hi = c - hw, c + hw
                if hi < Q0 or lo > Q1: continue
                L.append(lo); H.append(hi); C.append(j)
                if lo <= Q0 and hi >= Q1: break
    return np.array(L), np.array(H), np.array(C), Q0, Q1

def min_cover(L, H, C, Q0, Q1):
    if len(L) == 0: return math.inf
    o = np.argsort(L); heap = []; best = math.inf
    for i in o:
        lo, hi, c = L[i], H[i], C[i]
        if lo <= Q0: key = c
        else:
            while heap and heap[0][1] < lo: heapq.heappop(heap)
            if not heap: continue
            key = heap[0][0] + c
        heapq.heappush(heap, (key, hi))
        if hi >= Q1: best = min(best, key)
    return best

print(" N        const=cost/N^.2   m*/N^.2   r*(Amax used)")
for e in (13, 15, 17, 19, 21):
    N = 10 ** e; s = N ** 0.2; best = (math.inf, 0, 0)
    for cm in (0.3, 0.4, 0.5, 0.6, 0.8):
        m = max(1, round(cm * s))
        Amax = max(4, int(1.3 * (N ** 0.2 / cm) ** 0.5))   # a up to ~sqrt(r/ ) ; generous
        L, H, C, Q0, Q1 = candidates(N, m, Amax)
        tot = m + min_cover(L, H, C, Q0, Q1)
        if tot < best[0]: best = (tot, cm, Amax)
    print(f"1e{e}   {best[0]/s:10.4f}        {best[1]:.2f}      Amax={best[2]}", flush=True)
