"""Ronde 18, idee 6: padlengte door de eerste N oneven semipriemen (zonder priemgrens) in (a,b),
voor volgorde m, p-rijen (p vast, q oplopend), kolommen (a oplopend, dan b) en gretig dichtstbijzijnde-buur (rasterbucket)."""
import math, time, json
t0 = time.time()
def primes(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(3, n + 1) if s[i]]
LIM = 60000; P = primes(LIM // 3)
S = sorted((p * q, p, q) for i, p in enumerate(P) for q in P[i+1:] if p * q <= LIM)
def L(pts): return sum(math.hypot(pts[i+1][0]-pts[i][0], pts[i+1][1]-pts[i][1]) for i in range(len(pts)-1))
def greedy(pts):
    """gretig: steeds de dichtstbijzijnde nog niet bezochte stip, met rasterbuckets (celgrootte g)."""
    g = 8; buck = {}; rmax = max(max(x, y) for x, y in pts) // g + 2
    for i, (x, y) in enumerate(pts): buck.setdefault((x // g, y // g), []).append(i)
    bez = [False] * len(pts); cur = 0; bez[0] = True; tot = 0.0
    for _ in range(len(pts) - 1):
        x, y = pts[cur]; cx, cy = x // g, y // g; best = None; r = 0
        while best is None or (r - 1) * g < best[0] ** 0.5:
            for dx in range(-r, r + 1):
                for dy in range(-r, r + 1):
                    if max(abs(dx), abs(dy)) != r: continue
                    for j in buck.get((cx + dx, cy + dy), []):
                        if not bez[j]:
                            d2 = (pts[j][0]-x)**2 + (pts[j][1]-y)**2
                            if best is None or d2 < best[0]: best = (d2, j)
            r += 1
            if r > rmax: break
        d2, j = best; tot += d2 ** 0.5; bez[j] = True; cur = j
    return tot
uit = ['Ronde 18, idee 6: padlengte in (a,b) door de eerste N oneven semipriemen (geen priemgrens), lengte per stap',
       '%6s %8s %10s %10s %10s %10s %8s %8s %8s' % ('N', 'M', 'm-orde', 'p-rijen', 'kolommen', 'gretig', 'm/gretig', 'm/kol', 'stap/M')]
res = []
for N in (100, 300, 1000, 3000, 10000):
    sub = S[:N]; M = sub[-1][0]
    ab = [((p+q)//2, (q-p)//2) for m, p, q in sub]
    Lm = L(ab)
    Lp = L([((p+q)//2, (q-p)//2) for m, p, q in sorted(sub, key=lambda t: (t[1], t[2]))])
    Lk = L(sorted(ab))
    Lg = greedy(ab) if N <= 3000 else float('nan')   # gretig O(N·ring) te traag boven 3000 voor de 30 s-grens
    res.append((N, M, Lm, Lp, Lk, Lg))
    uit.append('%6d %8d %10.1f %10.1f %10.1f %10.1f %8.2f %8.2f %8.4f' % (N, M, Lm/N, Lp/N, Lk/N, Lg/N, Lm/Lg, Lm/Lk, Lm/N/M))
# schaalgedrag m-orde: stap ~ ? (afmeting hoorn ~ M/6 ~ N ln N / 6)
xs = [math.log(r[0]) for r in res]; ys = [math.log(r[2]/r[0]) for r in res]
n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
sl = sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs)
xs2 = [math.log(r[0]) for r in res if r[5] == r[5]]; ys2 = [math.log(r[5]/r[0]) for r in res if r[5] == r[5]]
mx2 = sum(xs2)/len(xs2); my2 = sum(ys2)/len(ys2)
sl2 = sum((x-mx2)*(y-my2) for x, y in zip(xs2, ys2)) / sum((x-mx2)**2 for x in xs2)
uit.append('schaalgedrag staplengte: m-orde ~ N^%.2f, gretig ~ N^%.2f (N<=3000); hoorn-afmeting M/6 ~ N^1.1; m-orde stap ≈ M/20' % (sl, sl2))
uit.append('tijd %.1f s' % (time.time() - t0))
open('results/r18_06.txt', 'w').write('\n'.join(uit)); print('\n'.join(uit))
