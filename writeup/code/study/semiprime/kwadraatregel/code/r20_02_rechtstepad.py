"""Ronde 20, idee 2: rechtste pad door het veld. Minimaliseer de gemiddelde draaihoek (rad per stap) van een polylijn door de
eerste N stippen (op m) van het veld, in (b,a). Ordeningen: m, willekeurig, p-rij, p-rij boustrofedon, kolom a, theta-gesorteerd,
gretig-kleinste-hoek, en 2-opt op de draaihoek. Ondergrens 0 (collineair)."""
import sys, math, time, random
sys.path.insert(0, 'code')
from r19_common import *
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
D = veld(); Dm = sorted(D, key=lambda r: r[2])
def ang(p0, p1, p2):
    a1 = math.atan2(p1[1]-p0[1], p1[0]-p0[0]); a2 = math.atan2(p2[1]-p1[1], p2[0]-p1[0]); d = abs(a2-a1)
    return 2*math.pi - d if d > math.pi else d
def draai(P):
    return sum(ang(P[i-1], P[i], P[i+1]) for i in range(1, len(P)-1)) / (len(P)-2)
def lengte(P): return sum(math.dist(P[i], P[i+1]) for i in range(len(P)-1))
def gretig_hoek(P):
    """start bij kleinste a; eerste stap naar dichtste buur; dan telkens het onbezochte punt met de kleinste draaihoek."""
    rest = set(range(len(P))); i0 = min(rest, key=lambda i: (P[i][1], P[i][0])); rest.remove(i0); pad = [i0]
    i1 = min(rest, key=lambda i: math.dist(P[i0], P[i])); rest.remove(i1); pad.append(i1)
    while rest:
        a, b = P[pad[-2]], P[pad[-1]]
        nxt = min(rest, key=lambda i: (ang(a, b, P[i]), math.dist(b, P[i]))); rest.remove(nxt); pad.append(nxt)
    return [P[i] for i in pad]
def twee_opt(P, passes=50, tlim=20):
    """2-opt op de som van draaihoeken: omkeren van segment [i..j] verandert alleen de hoeken bij de 4 randpunten."""
    P = list(P); n = len(P); t1 = time.time()
    def hoek_bij(k):
        return ang(P[k-1], P[k], P[k+1]) if 0 < k < n-1 else 0.0
    for _ in range(passes):
        verbeterd = False
        for i in range(1, n-1):
            for j in range(i+1, n):
                # hoeken die veranderen: bij i-1, i, j, j+1 (indices die bestaan)
                idx = [k for k in (i-1, i, j, j+1) if 0 < k < n-1]
                oud = sum(hoek_bij(k) for k in idx)
                P[i:j+1] = P[i:j+1][::-1]
                nieuw = sum(hoek_bij(k) for k in idx)
                if nieuw < oud - 1e-12: verbeterd = True
                else: P[i:j+1] = P[i:j+1][::-1]
            if time.time() - t1 > tlim: break
        if not verbeterd or time.time() - t1 > tlim: break
    return P
rng = random.Random(20)
pr("# Ronde 20 idee 2: rechtste pad door de eerste N veldstippen (op m), coordinaten (b,a); maat = gemiddelde absolute draaihoek per stap (rad; 0 = recht, pi = terug), ook padlengte")
for N in (100, 1000):
    rows = Dm[:N]; P = [(r[1], r[0]) for r in rows]   # (b,a)
    pr(f"\n=== N = {N} (m tot {rows[-1][2]})")
    def rep(naam, Q, extra=''):
        pr(f"  {naam:<34} draai={draai(Q):.3f} rad ({math.degrees(draai(Q)):5.1f} graden)  lengte={lengte(Q):9.0f}{extra}")
    rep("volgorde m", P)
    R = list(P); rng.shuffle(R); rep("willekeurig", R)
    prow = [(r[1], r[0]) for r in sorted(rows, key=lambda r: (r[3], r[4]))]; rep("p-rij (p vast, q oplopend)", prow)
    # boustrofedon: rijen afwisselend op- en aflopend
    bou = []; 
    for k, p in enumerate(sorted(set(r[3] for r in rows))):
        rij = sorted([(r[1], r[0]) for r in rows if r[3] == p]); bou += rij if k % 2 == 0 else rij[::-1]
    rep("p-rij boustrofedon", bou)
    qrow = [(r[1], r[0]) for r in sorted(rows, key=lambda r: (r[4], r[3]))]; rep("q-rij (q vast, p oplopend)", qrow)
    kol = [(r[1], r[0]) for r in sorted(rows, key=lambda r: (r[0], r[1]))]; rep("kolom a (a vast, b oplopend)", kol)
    kolb = []
    for k, a in enumerate(sorted(set(r[0] for r in rows))):
        rij = sorted([(r[1], r[0]) for r in rows if r[0] == a]); kolb += rij if k % 2 == 0 else rij[::-1]
    rep("kolom a boustrofedon", kolb)
    th = [(r[1], r[0]) for r in sorted(rows, key=lambda r: (r[1]/r[0], r[0]))]; rep("theta-gesorteerd (b/a)", th)
    rad = [(r[1], r[0]) for r in sorted(rows, key=lambda r: (r[0]*r[0]+r[1]*r[1]))]; rep("straal-gesorteerd (a^2+b^2)", rad)
    G = gretig_hoek(P); rep("gretig kleinste hoek", G)
    tl = 15 if N == 100 else 25
    T = twee_opt(G, tlim=tl); rep(f"2-opt op draaihoek vanaf gretig ({tl} s)", T)
    T2 = twee_opt(kolb, tlim=8); rep("2-opt vanaf kolom-boustrofedon (8 s)", T2)
    aantal_rijen = len(set(r[3] for r in rows)); pr(f"  (aantal p-rijen {aantal_rijen}: ondergrens voor p-rij-volgorde ~ rijwissels*pi/N = {aantal_rijen*math.pi/N:.3f}; boustrofedon ~ rijwissels*(pi/2)/N)")
    pr(f"  tijd tot nu {time.time()-t0:.1f} s")
pr("\nPuzzelrijen (7, op m) in (b,a): draai = %.3f rad; beste volgorde van de 7 (alle 5040 permutaties):" % draai([((r[2],),) for r in []] or [(1,4),(2,5),(5,8),(4,9),(3,10),(9,14),(4,15)]))
import itertools
PZ = [(1,4),(2,5),(5,8),(4,9),(3,10),(9,14),(4,15)]
best = min(itertools.permutations(PZ), key=draai); pr(f"  minimale draai {draai(best):.3f} rad via {best}")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r20_02.txt', 'w').write('\n'.join(out) + '\n')
