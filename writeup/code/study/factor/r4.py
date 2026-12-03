import math, heapq, sys
from math import gcd
import numpy as np

def candidates(N, m, Amax, capmult):
    sN = math.sqrt(N); Q0, Q1 = sN, 2 * sN
    r_ref = max(1, round(0.25 * N ** 0.2))
    L, H, C = [], [], []
    for a in range(1, Amax + 1):
        for b in range(max(1, int(a * 0.8)), int(a * 4.4) + 2):
            if gcd(a, b) != 1: continue
            k = a * b; rk = math.sqrt(k * N); x0 = 2 * rk
            # window needed to reach Q0 and Q1 from this pair
            need = max(a * Q0 + b * N / Q0, a * Q1 + b * N / Q1) - x0
            wl = sN / (4 * r_ref * math.sqrt(k))           # lemma window at r_ref, for the cap
            J = int(min(math.ceil(need / m), max(4, capmult * wl / m)))
            for j in range(1, max(1, J) + 1):
                w = j * m
                c = (x0 + w) / (2 * a); hw = math.sqrt(4 * rk * w + w * w) / (2 * a)
                lo, hi = c - hw, c + hw
                if hi < Q0 or lo > Q1: continue
                L.append(lo); H.append(hi); C.append(j)
                if hi >= Q1 and lo <= Q0: break
    return np.array(L), np.array(H), np.array(C), Q0, Q1

def min_cover(L, H, C, Q0, Q1):
    order = np.argsort(L)
    heap = []; best = math.inf
    for i in order:
        lo, hi, c = L[i], H[i], C[i]
        if lo <= Q0:
            key = c
        else:
            while heap and heap[0][1] < lo: heapq.heappop(heap)
            if not heap: continue
            key = heap[0][0] + c
        heapq.heappush(heap, (key, hi))
        if hi >= Q1: best = min(best, key)
    return best

def harvey_cost(N, m, r):
    sN = math.sqrt(N); Q0, Q1 = sN, 2 * sN; cost = 0; iv = []
    for a in range(1, r + 1):
        for b in range(1, r // a + 1):
            if gcd(a, b) != 1: continue
            k = a * b; rk = math.sqrt(k * N); x0 = 2 * rk
            w = sN / (4 * r * math.sqrt(k))
            j = max(1, math.ceil(w / m)); w = j * m
            c = (x0 + w) / (2 * a); hw = math.sqrt(4 * rk * w + w * w) / (2 * a)
            if c + hw < Q0 or c - hw > Q1: continue
            cost += j; iv.append((c - hw, c + hw))
    iv.sort(); reach = Q0; ok = True
    for lo, hi in iv:
        if lo > reach: ok = False; break
        reach = max(reach, hi)
    return cost, ok and reach >= Q1

if __name__ == '__main__':
    capmult = float(sys.argv[1]) if len(sys.argv) > 1 else 8
    amult = float(sys.argv[2]) if len(sys.argv) > 2 else 2
    exps = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else [14, 18, 22, 26, 30]
    print(f'cap {capmult}, Amax = {amult} * N^0.1')
    for e in exps:
        N = 10 ** e; s = N ** 0.2
        Amax = max(4, int(amult * N ** 0.1))
        rows = []
        for cm in (0.125, 0.25, 0.5, 1, 2, 4):
            m = max(1, round(cm * s))
            L, H, C, Q0, Q1 = candidates(N, m, Amax, capmult)
            opt = min_cover(L, H, C, Q0, Q1)
            rows.append((m + opt, cm, opt, len(L)))
        tot, cm, opt, nc = min(rows)
        hv = min((harvey_cost(N, round(c2 * s), max(1, round(cr * s)))[0] + round(c2 * s), cr, c2)
                 for cr in (0.0625, 0.125, 0.25, 0.5) for c2 in (0.25, 0.5, 1, 2))
        okH = harvey_cost(N, round(hv[2] * s), max(1, round(hv[1] * s)))[1]
        print(f'N=1e{e}: optimum {tot:9d} = {tot/s:6.3f} N^0.2 (m={cm} N^0.2, {nc} candidates) | '
              f'Harvey best {hv[0]:9d} = {hv[0]/s:6.3f} N^0.2 (r={hv[1]}, m={hv[2]}, covers {okH}) '
              f'| ratio {hv[0]/tot:5.2f}', flush=True)
