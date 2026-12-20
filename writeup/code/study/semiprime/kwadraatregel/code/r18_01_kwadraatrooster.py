"""Ronde 18, idee 1: priemen plotten in het kwadraatrooster (x,y) = (b², a²).
m ligt op de rechte y = x + m; roosterpunten erop = oplossingen a² − b² = m met a > b ≥ 0, d.w.z. delerparen (d, m/d) met d < √m
(a = (d + m/d)/2, b = (m/d − d)/2, geheel want m oneven). Aantal punten = τ(m)/2 (m geen kwadraat) of (τ(m)+1)/2 (kwadraat, b = 0).
Priem ⇔ precies één punt (het triviale (b,a) = ((p−1)/2, (p+1)/2))."""
import time, math, collections, sys
t0 = time.time()
N = 10**5
# zeef τ(m) voor oneven m ≤ N
tau = [0] * (N + 1)
for d in range(1, N + 1):
    for k in range(d, N + 1, d): tau[k] += 1
isp = bytearray([1]) * (N + 1); isp[0] = isp[1] = 0
for i in range(2, int(N**0.5) + 1):
    if isp[i]: isp[i*i::i] = bytearray(len(isp[i*i::i]))
def punten(m):  # roosterpunten (b², a²) op y = x + m, direct geteld
    n = 0
    for d in range(1, int(math.isqrt(m)) + 1):
        if m % d == 0: n += 1
    return n
# exacte toets: punten(m) == τ(m)/2 (niet-kwadraat) of (τ(m)+1)/2 (kwadraat), en één punt ⇔ priem
fout = 0; een = 0; priem = 0
for m in range(3, N + 1, 2):
    pt = punten(m)
    verwacht = (tau[m] + 1) // 2 if math.isqrt(m)**2 == m else tau[m] // 2
    if pt != verwacht: fout += 1
    if pt == 1: een += 1
    if isp[m]: priem += 1
    if (pt == 1) != bool(isp[m]): fout += 1
lines = [f"Ronde 18, idee 1: kwadraatrooster (b², a²), oneven m van 3 tot {N}",
         f"punten op y = x + m == τ(m)/2 (resp. (τ+1)/2 voor kwadraten) en 'één punt ⇔ priem': {fout} fouten",
         f"rechten met precies één roosterpunt: {een}; oneven priemen ≤ {N}: {priem}"]
# puzzelrijen en veld: semipriem p<q ⇔ precies 2 punten
PUZ = [15, 21, 39, 65, 91, 115, 209]
lines.append("puzzelrijen: " + ", ".join(f"{m}: {punten(m)} punten" for m in PUZ))
import json
D = json.load(open('results/lijst_13861.json'))['rows']
tw = collections.Counter(punten(r[2]) for r in D)
lines.append(f"veld 13 861 stippen: aantal punten per rechte = {dict(tw)} (allen 2: triviaal + (b,a))")
# telling per aantal punten
hist = collections.Counter()
for m in range(3, N + 1, 2): hist[punten(m)] += 1
lines.append("verdeling aantal punten per rechte (oneven m ≤ 1e5): " + ", ".join(f"{k}:{v}" for k, v in sorted(hist.items())[:8]) + " ...")
# beeld: (b², a²) voor m ≤ 400: alle roosterpunten op rechten y = x + m, priemen rood (één punt), semipriemen blauw, rest grijs
sys.argv = ['x']
exec(open('code/raster_png.py').read().split("A = [r[0] for r in D]")[0])
M = 400; S = 160  # zichtvenster x ≤ 160² ... te groot; neem assen in wortel-schaal? Nee: het punt is juist het kwadraatrooster. Venster x,y ≤ 1600 (b ≤ 40, a ≤ 40)
XM = 1600; W = 820; H = 820; m0 = 20
sx = lambda x: m0 + x / XM * (W - m0 - 10); sy = lambda y: (H - m0 - 10) - y / XM * (H - m0 - 10) + 10
im = Img(W, H)
# rasterlijnen op kwadraten b², a²
for k in range(0, 41):
    v = k * k
    c = COL['grid10'] if k % 10 == 0 else COL['grid']
    im.rect(int(sx(v)), 10, int(sx(v)) + 1, H - m0, c); im.rect(m0, int(sy(v)), W - 10, int(sy(v)) + 1, c)
# rechten y = x + m voor oneven m ≤ 400, kleur naar aantal punten
def kl(m):
    n = punten(m)
    return (209, 59, 59) if n == 1 else (42, 120, 214) if n == 2 and math.isqrt(m)**2 != m else (170, 168, 160)
for m in range(3, M + 1, 2):
    c = kl(m)
    for t in range(0, int(XM - m) + 1, 2):
        im.put(int(sx(t)), int(sy(t + m)), c)
# roosterpunten
for m in range(3, M + 1, 2):
    for d in range(1, math.isqrt(m) + 1):
        if m % d == 0:
            e = m // d; a = (d + e) // 2; b = (e - d) // 2
            if a * a <= XM: im.disc(sx(b * b), sy(a * a), 3, kl(m))
for k in (10, 20, 30, 40): im.text(int(sx(k * k)) - 4, H - 8, k * k, COL['ink']); im.text(1, int(sy(k * k)) - 2, k * k, COL['ink'])
im.save('results/beelden/11_kwadraatrooster_priemen.png')
lines.append("beeld results/beelden/11_kwadraatrooster_priemen.png: rechten y = x + m (m oneven ≤ 400) met hun roosterpunten; rood = 1 punt (priem), blauw = 2 punten (semipriem p<q), grijs = meer/kwadraat")
lines.append(f"rekentijd {time.time() - t0:.1f} s")
open('results/r18_01.txt', 'w').write("\n".join(lines) + "\n"); print("\n".join(lines))
