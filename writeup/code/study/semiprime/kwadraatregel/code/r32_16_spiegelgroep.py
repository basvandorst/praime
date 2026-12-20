"""32-16 ⟨10⟩ en 1 − ⟨10⟩ mod p: de 10-adische periode van 1/p heeft een lag-regel a(n)=a(n−J)+a(n−N)
precies als p | 10^N + 10^J − 1, en dat kan iff er een u ∈ ⟨10⟩ is met 1 − u ∈ ⟨10⟩, d.w.z. de ondergroep
⟨10⟩ ⊂ (Z/p)* snijdt haar spiegelbeeld x → 1 − x. Faalt onder 1000 voor p = 3, 11, 37, 41, 73, 101, 137,
239, 271, 281, 641, 859 (Marsaglia–Zaman add-with-carry basis 10; praime 1230/1238, puzzel 12)."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
t0 = time.time()

def groep(p):
    """⟨10⟩ = {10^j mod p} als frozenset (p ∤ 10)."""
    s = set(); x = 1
    while x not in s:
        s.add(x); x = x * 10 % p
    return s
def overlap(p):
    """residuen die zowel in ⟨10⟩ als in 1−⟨10⟩ zitten."""
    G = groep(p); M = {(1 - u) % p for u in G}
    return G, M, (G & M)

# ---- controlemeting: welke priemen onder 1000 falen (geen overlap) ----
fout = []
for p in C.priemen(1000):
    if p in (2, 5): continue
    G, M, O = overlap(p)
    if not O: fout.append(p)
print('priemen < 1000 zonder overlap ⟨10⟩ ∩ (1−⟨10⟩):', fout)
print('  verwacht (praime/puzzel 12, incl. de triviale p=3):', [3, 11, 37, 41, 73, 101, 137, 239, 271, 281, 641, 859])
# equivalentie met de lag-regel p | 10^N + 10^J − 1 direct checken voor alle faalpriemen
def heeft_lagregel(p, M=2000):
    machten = [pow(10, j, p) for j in range(M)]
    s = set(machten)
    for N in range(1, M):
        if (1 - machten[N]) % p in s: return True
    return False
klopt = all(heeft_lagregel(p) == bool(overlap(p)[2]) for p in C.priemen(1000) if p not in (2, 5))
print('lag-regel (∃N,J: p|10^N+10^J−1)  ==  overlap ≠ ∅  voor alle p<1000:', klopt)
aandeel = sum(1 for p in C.priemen(2000) if p not in (2, 5) and overlap(p)[2]) / (len(C.priemen(2000)) - 2)
print(f'aandeel priemen < 2000 MET lag-regel: {aandeel:.4f}')

# ---------- beeld ----------
GRIJS = (205, 205, 205); BLAUW = (40, 90, 205); ORANJE = (232, 140, 28); GROEN = (26, 170, 62); ROOD = (212, 40, 40)
PR16 = [p for p in C.priemen(100) if p not in (2, 3, 5)]   # 7 … 97

def cirkel(img, cx, cy, R, p, groot=False):
    G, M, O = overlap(p)
    rp = 3 if groot else 1.6
    for r in range(p):
        a = 2 * math.pi * r / p - math.pi / 2
        x = cx + R * math.cos(a); y = cy + R * math.sin(a)
        if r in O:   img.disc(x, y, rp + (2 if groot else 1), GROEN)
        elif r in G: img.disc(x, y, rp + (0.5 if groot else 0), BLAUW)
        elif r in M: img.disc(x, y, rp - (0 if groot else 0.4), ORANJE)
        else:        img.disc(x, y, 1 if groot else 0.6, GRIJS)
    if not O:                                    # faalt: rode ring eromheen
        img.ring(cx, cy, R + (14 if groot else 8), 3 if groot else 2, ROOD)
    img.text(int(cx) - (12 if groot else 8), int(cy) - (8 if groot else 5), str(p),
             C.ZWART, 3 if groot else 2)

# uit: raster 5×5 van de priemen 7…97
img = C.Img(900, 900)
cols = 5; cell = 176; R = 64
for i, p in enumerate(PR16):
    cx = 60 + (i % cols) * cell + cell / 2 - 60
    cy = 70 + (i // cols) * cell
    cx = 95 + (i % cols) * 170; cy = 95 + (i // cols) * 170
    cirkel(img, cx, cy, R, p)
# rood kader om de eerste vier cirkels (7, 11, 13, 17) die in 'in' groot staan
for (ax, ay, bx, by) in [(12, 12, 690, 12), (690, 12, 690, 188), (690, 188, 12, 188), (12, 188, 12, 12)]:
    n = int(max(abs(bx - ax), abs(by - ay)))
    for t in range(n + 1):
        X = int(ax + (bx - ax) * t / n); Y = int(ay + (by - ay) * t / n)
        for d in (-1, 0, 1): img.put(X + d, Y, ROOD); img.put(X, Y + d, ROOD)
img.save(C.OUT + '3216_spiegelgroep_uit.png')

# in: vier priemen groot (7 werkt, 11 faalt, 13 werkt, 17 werkt)
img = C.Img(900, 900)
for i, p in enumerate((7, 11, 13, 17)):
    cx = 240 + (i % 2) * 430; cy = 240 + (i // 2) * 430
    cirkel(img, cx, cy, 170, p, groot=True)
    G, M, O = overlap(p)
    img.text(int(cx) - 40, int(cy) + 195, str(len(O)), GROEN if O else ROOD, 3)
img.save(C.OUT + '3216_spiegelgroep_in.png')
print('tijd', round(time.time() - t0, 1), 's')
