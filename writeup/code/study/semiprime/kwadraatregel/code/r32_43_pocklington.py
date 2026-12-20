"""32-43 Pocklington/Morrison-rondes. Ronde 0 = {2}. Een priem N krijgt ronde g+1 als de priemen met ronde <= g die N-1 en
N+1 delen samen delen F1 | N-1 en F2 | N+1 leveren met lcm(F1,F2)^2 > N (Pocklington 1914 voor N-1, Morrison 1975 voor N+1,
gecombineerd Brillhart-Lehmer-Selfridge 1975); vereenvoudiging: alleen het factorcriterium, geen getuige-test.
Boven: elke priem N <= 10^6 als stip op (ln N, ronde) met de gemiddelde ronde per bin (zwart) en de praime-regel log4(ln N) + 0,51 (rood).
Onder/in: de eerste priemen per ronde met kanten naar hun helpers. Eigen constructie (praime FINDINGS:260)."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
T0 = time.time()
LIM = 10 ** 6
spf = list(range(LIM + 2))
for i in range(2, int((LIM + 1) ** .5) + 1):
    if spf[i] == i:
        for j in range(i * i, LIM + 2, i):
            if spf[j] == j: spf[j] = i
def fact(n):
    out = {}
    while n > 1:
        p = spf[n]; n //= p; out[p] = out.get(p, 0) + 1
    return out
ronde = {2: 0}; helpers = {}
P = [p for p in range(3, LIM + 1) if spf[p] == p]
for N in P:
    fm = fact(N - 1); fp = fact(N + 1)
    rs = sorted(set(ronde[q] for q in fm) | set(ronde[q] for q in fp))
    for g in rs:
        F1 = 1; F2 = 1; H = []
        for q, e in fm.items():
            if ronde[q] <= g: F1 *= q ** e; H.append(q)
        for q, e in fp.items():
            if ronde[q] <= g: F2 *= q ** e; H.append(q)
        L = F1 * F2 // math.gcd(F1, F2)
        if L * L > N: ronde[N] = g + 1; helpers[N] = (g, [q for q in H if ronde[q] == g]); break
    else: raise SystemExit(f'geen ronde voor {N}')
eerste = {}
for N in P:
    eerste.setdefault(ronde[N], N)
print('eerste priem per ronde:', dict(sorted(eerste.items())), ' (praime: 3, 19, 173, 21767, 1688173)')
tot = {}
for N in P: tot[ronde[N]] = tot.get(ronde[N], 0) + 1
print('aantal per ronde tot 1e6:', dict(sorted(tot.items())))
# gemiddelde ronde per grootteklasse tegen log4(ln N) + 0.51
bins = {}
for N in P:
    b = int(math.log2(N)); bins.setdefault(b, []).append(ronde[N])
print('grootteklasse 2^b: gemiddelde ronde  |  log4(ln N)+0,51 (N = 2^(b+0.5)):')
afw = []
for b in sorted(bins):
    if len(bins[b]) < 30: continue
    m = sum(bins[b]) / len(bins[b]); regel = math.log(math.log(2 ** (b + .5))) / math.log(4) + 0.51; afw.append(m - regel)
    print(f'  b={b:2d}: {m:.3f}  |  {regel:.3f}   verschil {m-regel:+.3f}  (n={len(bins[b])})')
print('max |verschil| =', round(max(abs(a) for a in afw), 3), ' (praime: binnen 0,05)')
# Proth-controle: ronde 1 = k*2^m +- 1 met k < 2^m?
def proth(N):
    for s in (-1, 1):
        M = N - s; m = (M & -M).bit_length() - 1; k = M >> m
        if k < (1 << m) and (M == (1 << m) * k): return True
    return False
r1 = [N for N in P if ronde[N] == 1]; pr = sum(1 for N in r1 if proth(N))
print(f'ronde 1: {len(r1)} priemen, waarvan Proth-vorm k·2^m ± 1 met k < 2^m: {pr}')
KL = {0: (20, 20, 20), 1: (31, 119, 180), 2: (44, 160, 44), 3: (255, 127, 14), 4: (214, 39, 40), 5: (148, 103, 189)}
def keten(N, diep=0):
    """kanten N -> helpers van ronde g (recursief tot 2)."""
    out = []
    if N in helpers:
        for q in helpers[N][1]: out.append((N, q)); out += keten(q, diep + 1)
    return out
def teken(img, uit):
    if uit:
        A = Paneel(img, 50, 0, 900, 560, 0.5, math.log(LIM) + 0.3, -0.6, 5.8)
        A.yas(1, label=True)
        for e in range(1, 7): A.lijn(math.log(10 ** e), -0.6, math.log(10 ** e), 5.8, C.RASTER); A.tekst(math.log(10 ** e) + 0.03, -0.25, '1e' + str(e), C.ZWART, 2)
        for i, N in enumerate(P):
            if N > 50000 and i % 7: continue
            A.stip(math.log(N), ronde[N] + 0.35 * (((N * 7919) % 101) / 101 - 0.5), 0.5, KL[ronde[N]])
        xs = []; ys = []
        for b in sorted(bins):
            xs.append(math.log(2 ** (b + .5))); ys.append(sum(bins[b]) / len(bins[b]))
        A.kromme(xs, ys, C.ZWART, 3)
        t = [0.5 + i * 0.02 for i in range(700)]; A.kromme(t, [math.log(max(u, 1.01)) / math.log(4) + 0.51 for u in t], (200, 40, 40), 2)
        for g, N in sorted(eerste.items()): A.tekst(math.log(N) + 0.05, g + 0.5, str(N), KL[g], 2)
        A.rand()
        B = Paneel(img, 50, 580, 900, 900, 0, 1, 0, 1)
    else: B = Paneel(img, 50, 0, 900, 900, 0, 1, 0, 1)
    # ketenpaneel: x = ln N / ln(max), y = ronde
    top = 21767 if uit else 173
    nodes = set(); edges = []
    for N in ([eerste[4], eerste[3], eerste[2]] if uit else [173, 19, 3, 101, 89, 61, 127]):
        e = keten(N); edges += e
        for a, b in e: nodes.add(a); nodes.add(b)
    Bx = Paneel(img, B.X0, B.Y0, B.X1, B.Y1, -0.3, math.log(top) + 0.6, -0.5, (4.6 if uit else 3.6))
    Bx.yas(1, label=True)
    for a, b in edges: Bx.lijn(math.log(a), ronde[a], math.log(b), ronde[b], (170, 170, 170))
    for n in sorted(nodes):
        Bx.stip(math.log(n), ronde[n], 4 if uit else 6, KL[ronde[n]]); Bx.tekst(math.log(n) + 0.05, ronde[n] + 0.25, str(n), C.ZWART, 2)
    Bx.rand()
    return B
img = C.Img(900, 900); B = teken(img, True); img.save(C.OUT + '3243_pocklington_uit.png')
# kader: het in-beeld toont het ketenpaneel voor N <= 173 (ln 173 ≈ 5.15), teken het als rood vak in het uit-ketenpaneel
img2 = C.Img(900, 900); B = teken(img2, True)
Bx = Paneel(img2, B.X0, B.Y0, B.X1, B.Y1, -0.3, math.log(21767) + 0.6, -0.5, 4.6); Bx.kader(-0.3, math.log(173) + 0.6, -0.5, 3.6); img2.save(C.OUT + '3243_pocklington_uit.png')
img = C.Img(900, 900); teken(img, False); img.save(C.OUT + '3243_pocklington_in.png')
print('klaar', round(time.time() - T0, 1), 's')
