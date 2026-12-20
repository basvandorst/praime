"""Vorm 20: Voronoi-kaart (Dirichlet 1850, Voronoi 1908) in Manhattan-afstand van het (a,b)-veld op het raster 0…300:
multi-bron BFS (L1-afstand = roosterafstand met 4 buren); cel gekleurd naar p van de dichtstbijzijnde stip."""
import sys, math, time
from collections import deque
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
N = 300
sites = [(a, b, p) for a, b, m, p, q in C.S if a <= N]
lab = [[-1] * (N + 1) for _ in range(N + 1)]; dist = [[-1] * (N + 1) for _ in range(N + 1)]
Q = deque()
for k, (a, b, p) in enumerate(sites): lab[a][b] = k; dist[a][b] = 0; Q.append((a, b))
while Q:
    x, y = Q.popleft(); d = dist[x][y] + 1; k = lab[x][y]
    for u, w in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
        if 0 <= u <= N and 0 <= w <= N and lab[u][w] < 0: lab[u][w] = k; dist[u][w] = d; Q.append((u, w))
# meting: celgroottes binnen de strook 9 < a²−b² ≤ m_N (waar de lijst leeft), diepste gat
def strook(x, y): return 9 < x * x - y * y <= C.mN
opp = {}; diep = (0, 0, 0)
for x in range(N + 1):
    for y in range(x):
        if not strook(x, y): continue
        opp[lab[x][y]] = opp.get(lab[x][y], 0) + 1
        if dist[x][y] > diep[0]: diep = (dist[x][y], x, y)
g = sorted(opp.values()); n = len(g)
print(f"{len(sites)} stippen met a ≤ {N}; strook-roosterpunten {sum(g)}; cellen: gemiddeld {sum(g)/n:.1f}, mediaan {g[n//2]}, grootste {g[-1]}, kleinste {g[0]}")
print(f"diepste gat (grootste Manhattan-afstand tot een stip in de strook): {diep[0]} bij (a,b)=({diep[1]},{diep[2]})")
per_p = {}
for k, (a, b, p) in enumerate(sites): per_p.setdefault(p, [0, 0]); per_p[p][0] += 1; per_p[p][1] += opp.get(k, 0)
print("aandeel stippen / aandeel oppervlak per p:", {p: (round(c / len(sites), 3), round(o / sum(g), 3)) for p, (c, o) in sorted(per_p.items())[:5]})
def tint(p, k):
    c = C.kleur(p); f = 0.72 + 0.28 * ((k * 7919) % 5) / 4
    return tuple(int(255 - (255 - ch) * f) for ch in c)
def teken(v, r):
    fijn = v.x1 - v.x0 <= 80
    x0, x1 = max(0, int(v.x0)), min(N, int(v.x1) + 1); y0, y1 = max(0, int(v.y0)), min(N, int(v.y1) + 1)
    for x in range(x0, x1 + 1):
        for y in range(y0, y1 + 1):
            k = lab[x][y]; v.vak(x - 0.5, y - 0.5, 1.02, 1.02, tint(sites[k][2], k) if strook(x, y) else C.LICHT)
    if fijn:                                               # celgrenzen
        for x in range(x0, x1):
            for y in range(y0, y1):
                if not strook(x, y): continue
                if lab[x][y] != lab[x + 1][y] and strook(x + 1, y): v.lijn(x + 0.5, y - 0.5, x + 0.5, y + 0.5, (70, 70, 70))
                if lab[x][y] != lab[x][y + 1] and strook(x, y + 1): v.lijn(x - 0.5, y + 0.5, x + 0.5, y + 0.5, (70, 70, 70))
    v.lijn(0, 0, v.x1, v.x1, C.ZWART)
    for a, b, p in sites: v.stip(a, b, r, C.ZWART)
    if fijn: v.stip(diep[1], diep[2], r + 2, (220, 30, 30))
C.tweeluik('3120_voronoi', teken, (-0.5, N + 0.5, -0.5, N + 0.5), (-0.5, 60.5, -0.5, 60.5), r_uit=0.9, r_in=4.0)
print(f"tijd {time.time()-t0:.1f}s")
