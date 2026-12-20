"""31-21 Stern-Brocot/Calkin-Wilf: q/p als knoop (x = p/q in (0,1), y = diepte), priemen als 1/p."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C

def kettingbreuk(a, b):
    """Wijzergetallen van a/b."""
    w = []
    while b: w.append(a // b); a, b = b, a % b
    return w
def diepte(p, q):            # diepte van q/p (= van p/q) in de Stern-Brocot-boom; 1/1 heeft diepte 0
    return sum(kettingbreuk(q, p)) - 1

pts = [(p / q, diepte(p, q), p) for (a, b, m, p, q) in C.S]
D = [d for _, d, _ in pts]
# Stern-Brocot-knopen in (0,1) tot diepte 11 (kinderen via mediant), voor de boomtekening
knopen = [((0, 1), (1, 2), (1, 1), 1)]          # (links, knoop, rechts, diepte)
takken = []
i = 0
while i < len(knopen):
    L, K, R, d = knopen[i]; i += 1
    if d >= 11: continue
    for buur in (L, R):
        kind = (K[0] + buur[0], K[1] + buur[1])
        takken.append((K[0] / K[1], d, kind[0] / kind[1], d + 1))
        knopen.append((min(K, buur, key=lambda f: f[0] / f[1]), kind, max(K, buur, key=lambda f: f[0] / f[1]), d + 1))

def teken(v, r):
    for xa, ya, xb, yb in takken: v.lijn(xa, ya, xb, yb, C.RASTER)
    for x, d, p in pts: v.stip(x, d, r, C.kleur(p))
    for p in C.PR: v.stip(1 / p, p - 1, r, C.ZWART)        # priemen p/1 ≅ 1/p: diepte p−1
dmax = max(D)
C.tweeluik('3121_sternbrocot', teken, (0, 1, -2, 400), (0, 1, -0.5, 40), r_uit=1.2, r_in=4.5)

# meting
a0 = [q // p for (_, _, _, p, q) in C.S]
med = sorted(D)[len(D) // 2]
aandeel_a0 = sum(a0) / sum(d + 1 for d in D)
boven = sum(1 for d in D if d > 400)
tw = [d for (_, _, _, p, q), d in zip(C.S, D) if q == p + 2]
print(f'diepte: mediaan {med}, max {dmax}, buiten uit-venster {boven}; aandeel eerste wijzergetal floor(q/p) in diepte+1: {aandeel_a0:.3f}')
print(f'tweelingen (q=p+2): {len(tw)}, diepte = (p+3)/2 klopt voor {sum(1 for (r, d) in zip([s for s in C.S if s[4]==s[3]+2], tw) if d == (r[3]+3)//2)}')
print(f'knopen met diepte <= 40 (in-venster): {sum(1 for d in D if d <= 40)} van 3000; priemen met diepte <= 40: {sum(1 for p in C.PR if p-1 <= 40)}')
